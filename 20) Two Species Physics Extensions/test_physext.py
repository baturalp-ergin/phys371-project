"""test_physext.py - stage 20 tests U1-U18 (PHYSEXT_2SPECIES.md C) -> data/test_report_physext.md.

  py -3.12 test_physext.py core   U1-U9, U12 (before the families; U7/U8 need data/MF_ramp.csv)
  py -3.12 test_physext.py all    every test (after all families and analyses)
Core tests U1-U6 failing -> stop and report (lean-mode rule). Expected values and tolerances are the spec's.
"""
import os

for _v in ("OMP_NUM_THREADS", "MKL_NUM_THREADS", "OPENBLAS_NUM_THREADS"):
    os.environ[_v] = "1"

import csv
import math
import sys

import numpy as np

sys.dont_write_bytecode = True
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import physext as P          # noqa: E402
import scgf_exact as G       # noqa: E402

DATA = P.DATA
RESULTS = []


def report(tid, test, expected, measured, verdict):
    RESULTS.append((tid, test, expected, measured, verdict))
    print(f"{tid}: {verdict} - {measured}")


def rows(name):
    path = os.path.join(DATA, name)
    if not os.path.exists(path):
        return None
    return list(csv.DictReader(l for l in open(path) if not l.startswith("#")))


def f(x):
    return float(x) if x not in ("", None) else float("nan")


# ================================================================================================ exact (U1-U4)
def test_U1():
    X = G.X
    worst = 0.0
    txt = []
    for tau in (None, 30.0):
        S = G.System(6, tau)
        l0, d1, _ = G.derivatives(S, G.CURRENTS["J1"])
        if tau is None:
            J1 = X.solve(6, X.article_rates(G.B0, G.B0), method="lu")["J1"]
        else:
            J1 = G.periodic_state(S)["J1"]
        worst = max(worst, abs(l0), abs(d1 - J1))
        txt.append(f"{'static' if tau is None else 'tau 30'}: lambda(0) = {l0:.1e}, lambda'(0) - J1 = {d1 - J1:.1e}")
    report("U1", "lambda(0) = 0, lambda'(0) = exact J1 (N = 6, static and tau = 30)", "|diff| <= 1e-8",
           "; ".join(txt), "pass" if worst <= 1e-8 else "FAIL")


def test_U2():
    ref = {"static": 1.0605, "tau30": 1.0284, "tau120": 0.7748}
    worst, txt = 0.0, []
    for case, tau in (("static", None), ("tau30", 30.0), ("tau120", 120.0)):
        _, d1, d2 = G.derivatives(G.System(6, tau), G.CURRENTS["J1"])
        F = d2 / d1
        rel = abs(F - ref[case]) / ref[case]
        worst = max(worst, rel)
        txt.append(f"{case} F1 = {F:.6f} (ref {ref[case]}, rel {rel:.1e})")
    report("U2", "lambda''(0)/lambda'(0) = [EXD] Y15 Fano values (N = 6)", "rel. diff <= 1e-4 (ref. given to 4-5 digits)",
           "; ".join(txt), "pass" if worst <= 1e-4 else "FAIL")


def test_U3():
    worst = 0.0
    for tau in (None, 30.0):
        S = G.System(6, tau)
        for s in (0.5, 1.0, -1.5):
            worst = max(worst, abs(G.scgf(S, s, G.CURRENTS["Jm"]) - G.scgf(S, -s, G.CURRENTS["Jm"])),
                        abs(G.scgf(S, s, G.CURRENTS["J1"]) - G.scgf(S, s, G.CURRENTS["J2"])))
    report("U3", "CP: lambda_-(s) = lambda_-(-s); lambda_J2 = lambda_J1 (N = 6, static and tau 30, 3 s values)",
           "<= 1e-9", f"max |diff| = {worst:.1e}", "pass" if worst <= 1e-9 else "FAIL")


def test_U4():
    worst, txt = 0.0, []
    for s, tau, cur in ((0.5, 30.0, "J1"), (-1.0, 6.0, "Jm"), (1.5, None, "Jtot")):
        S = G.System(6, tau)
        d = abs(G.scgf(S, s, G.CURRENTS[cur]) - G.scgf(S, s, G.CURRENTS[cur], force_sparse=True))
        worst = max(worst, d)
        txt.append(f"(s {s}, tau {tau}, {cur}) {d:.1e}")
    report("U4", "N = 6 dense (expm + eigvals) vs sparse (expm_multiply power iteration) lambda(s)", "<= 1e-8",
           "; ".join(txt), "pass" if worst <= 1e-8 else "FAIL")


# ================================================================================================ KMC / analysis core (U5, U6, U9, U12)
def test_U5():
    N, tau, seed = 50, 100.0, 2099001
    tail = ["--warm-periods", 20, "--periods", 200, "--blocks", 200, "--series", 4000, "--init", "all1", "--phase-bins", 2]
    a_drive = [N, 1, 1, 0, 0, 1, 0, 0, seed, "--drive", P.B0, P.DB, tau] + tail
    a_sched = [N, 1, 1, 0, 0, 1, 0, 0, seed, "--schedule", tau, P.schedule_text(P.bf_pieces(tau, 0.0))] + tail
    p1 = P.run_file(a_drive, os.path.join(DATA, "tests", "U5_drive.csv"))
    p2 = P.run_file(a_sched, os.path.join(DATA, "tests", "U5_schedule.csv"))
    b1, b2 = P.body_after_header(p1), P.body_after_header(p2)
    nd = sum(x != y for x, y in zip(b1, b2)) + abs(len(b1) - len(b2))
    report("U5", "BF schedule with h = 0 vs --drive, same seed (N = 50, tau = 100, 200 periods)",
           "bit-identical output sections", f"{len(b1)} lines, {nd} differ", "pass" if nd == 0 else "FAIL")


def test_U6():
    rng = np.random.default_rng(20)
    K, Pn, S = 20, 4000, 3
    A1, A2, th0, sig = 2.0, 1.0, 0.7, 3.0
    i = np.arange(K)
    c_all, q_all, ok = [], [], True
    for k in range(S):
        s = np.empty(Pn)
        s[0] = 1
        flips = rng.random(Pn) < 0.02                      # telegraph sign, lifetime ~50 periods
        for p in range(1, Pn):
            s[p] = -s[p - 1] if flips[p] else s[p - 1]
        nt = (50 + A1 * s[:, None] * np.cos(2 * np.pi * i / K - th0) + A2 * np.cos(4 * np.pi * i / K)
              + sig * rng.standard_normal((Pn, K)))
        c_all.append(np.fft.rfft(nt, axis=1) / K)
        q_all.append(0.3 * s + 0.05 * rng.standard_normal(Pn))
    r = P.p1_stats(c_all, q_all)
    R_true = A1 ** 2 / A2 ** 2
    # n_tot ~ A1 s cos(2 pi i/K - theta0) gives c1 = (A1/2) s e^{-i theta0}, so a = Re(c1 e^{-i theta}) is extremal
    # at theta* = -theta0 (DFT sign convention of period_fourier); theta* is defined modulo pi (Batur, 18 Dec: go U6)
    dth = (r["theta"] + th0 + math.pi / 2) % math.pi - math.pi / 2
    okR = abs(r["R"] - R_true) <= 2 * r["R_err"]
    okT = abs(dth) <= 2 * r["theta_err"]
    report("U6", "synthetic n_tot series (A1 = 2 with telegraph sign, A2 = 1, theta0 = 0.7, white noise 3): R and theta*",
           f"R = {R_true:g}, theta* = -theta0 (mod pi), both within 2 sigma",
           f"R = {r['R']:.3f} +- {r['R_err']:.3f}, theta* + theta0 = {dth:.4f} +- {r['theta_err']:.4f}, corr = {r['corr']:.3f}",
           "pass" if okR and okT else "FAIL")


def test_U9():
    import glob
    p = sorted(glob.glob(os.path.join(P.S16, "q1", "Q1_N100_db0.1_tau120_s0.csv")))[0]
    o = P.read(p)
    t, n1, n2 = P.pB.series(o)
    tw, tau = P.hnum(o, "t_warm"), 120.0
    dev = float(np.max(np.abs(t - (tw + np.arange(len(t)) * tau / 20))))
    report("U9", "P1 series alignment: sample times = t_warm + k tau/20 ([PB] Q1 N = 100, tau = 120)", "exact",
           f"max |t - t_warm - k tau/20| = {dev:.1e}", "pass" if dev == 0.0 else "FAIL")


def test_U12():
    tau = 300.0
    a = P.rp_args(100, tau, 0)
    a[a.index("--periods") + 1] = 2
    a[a.index("--warm-periods") + 1] = 1
    a[a.index("--blocks") + 1] = 2
    a[a.index("--series") + 1] = 400
    path = P.run_file(a, os.path.join(DATA, "tests", "U12_rp.csv"))
    o = P.read(path)
    echo = o["header"]["schedule (d:beta1:beta2)"]
    got = [tuple(float(v) for v in pc.split(":")) for pc in echo.split(",")]
    want = [tuple(float(v) for v in pc) for pc in P.rp_pieces(tau)]
    nd = sum(g != w for g, w in zip(got, want)) + abs(len(got) - len(want))
    L = len(" ".join(str(x) for x in a))
    report("U12", "RP command line (M = 200 pieces) accepted; header schedule echo = input", "exact",
           f"command {L} chars (< 32767), {len(got)} pieces echoed, {nd} differ", "pass" if nd == 0 else "FAIL")


# ================================================================================================ MF (U7, U8)
def mf_rows():
    r = rows("MF_ramp.csv")
    if r is None:
        return None, None
    hs = P.mf_hs()
    return r, hs


def test_U7():
    r, hs = mf_rows()
    if r is None:
        return report("U7", "MF lag exponent (continuous ramp)", "0.667 +- 0.03", "MF_ramp.csv missing", "not tested")
    c = sorted([x for x in r if x["kind"] == "cont" and math.isfinite(f(x["h_sw"]))], key=lambda x: f(x["r"]))
    slow = c[: len(c) // 2]
    fit = P.power_fit([f(x["r"]) for x in slow], [f(x["h_sw"]) - hs for x in slow])
    report("U7", "MF lag exponent: h_sw - h_s(N = 100) ~ r^nu, continuous ramp, slow half of the grid",
           "0.667 +- 0.03", f"nu = {fit['nu']:.4f} (+- {fit['nu_err']:.4f} fit), {fit['n']} points, h_s = {hs:.6f}",
           "pass" if abs(fit["nu"] - 2 / 3) <= 0.03 else "FAIL")


def test_U8():
    r, hs = mf_rows()
    if r is None:
        return report("U8", "MF staircase vs continuous h_sw", "< 5 %", "MF_ramp.csv missing", "not tested")
    c = {round(f(x["tau"])): f(x["h_sw"]) for x in r if x["kind"] == "cont"}
    s = {round(f(x["tau"])): f(x["h_sw"]) for x in r if x["kind"] == "stair"}
    d = [abs(s[k] - c[k]) / abs(c[k]) for k in c if k in s and math.isfinite(c[k]) and math.isfinite(s[k])]
    report("U8", "MF staircase (M = 200) vs continuous ramp: h_sw (all switching tau)", "difference < 5 %",
           f"max {100 * max(d):.2f} %, median {100 * np.median(d):.2f} % over {len(d)} tau",
           "pass" if d and max(d) < 0.05 else "FAIL")


# ================================================================================================ KMC families (U10, U11, U13, U14)
def test_U10():
    bf = rows("P2_bias_response.csv")
    q1 = rows(os.path.join("..", "..", "16) Two Species Drive Protocols B", "data", "Q1_summary.csv"))
    if bf is None:
        return report("U10", "BF N = 100, h = 0 vs [PB] Q1 <|Q_dyn|>", "within 3 sigma", "no BF table", "not tested")
    q = {round(f(r["tau"])): r for r in q1 if f(r["dbeta"]) == 0.1}
    zs = []
    for r in bf:
        if int(r["N"]) == 100:
            ref = q[round(f(r["tau"]))]
            zs.append((f(r["tau_over_N"]), (f(r["absQ"]) - f(ref["absQ"])) / math.hypot(f(r["absQ_err"]), f(ref["absQ_err"]))))
    worst = max(abs(z) for _, z in zs)
    report("U10", "BF N = 100, h = 0 reproduces [PB] Q1 <|Q_dyn|> at the 8 shared tau/N", "|z| <= 3 at all 8",
           "z = " + ", ".join(f"{x:g}: {z:+.1f}" for x, z in zs), "pass" if worst <= 3 else "FAIL")


def test_U11():
    bf = rows("P2_bias_response.csv")
    p1 = (rows("P1_fourier_existing.csv") or []) + (rows("P1_fourier_bf.csv") or [])
    if bf is None or not p1:
        return report("U11", "<Q>(h = 0) = 0 and <c1> = 0", "within 3 sigma", "tables missing", "not tested")
    zq = [f(r["meanQ_h0"]) / f(r["meanQ_h0_err"]) for r in bf]
    zc = [max(abs(f(r["c1_re"]) / f(r["c1_re_err"])), abs(f(r["c1_im"]) / f(r["c1_im_err"]))) for r in p1 if r["fam"] != "IP1"]
    nq, nc = sum(abs(z) > 3 for z in zq), sum(z > 3 for z in zc)
    report("U11", "<Q_dyn>(h = 0) = 0 (32 BF points) and ensemble <c1> = 0 (anti-phase P1 points, Re and Im)",
           "|z| <= 3 everywhere", f"Q: max |z| {max(map(abs, zq)):.1f} ({nq} > 3 of {len(zq)}); c1: max |z| {max(zc):.1f} "
           f"({nc} > 3 of {len(zc)})", "pass" if nq == 0 and nc == 0 else "FAIL")


def test_U13():
    bf = rows("P2_bias_response.csv")
    if bf is None:
        return report("U13", "chi_h > 0", "all > 0 or within 2 sigma", "no BF table", "not tested")
    bad = [(r["N"], r["tau_over_N"], h) for r in bf for h in ("0.0025", "0.005")
           if f(r[f"chi_h{h}"]) < -2 * f(r[f"chi_h{h}_err"])]
    report("U13", "sign of chi_h positive (h > 0 favours species 2)", "all > 0 or within 2 sigma of 0",
           f"{len(bad)} of {2 * len(bf)} negative beyond 2 sigma" + (f": {bad}" if bad else ""), "pass" if not bad else "FAIL")


def test_U14():
    bf = rows("P2_bias_response.csv")
    if bf is None:
        return report("U14", "linearity chi_h(0.0025) vs chi_h(0.005)", "report", "no BF table", "not tested")
    txt = []
    for N in P.BF_N:
        zz = []
        for r in bf:
            if int(r["N"]) == N:
                a, b = f(r["chi_h0.0025"]), f(r["chi_h0.005"])
                z = (a - b) / math.hypot(f(r["chi_h0.0025_err"]), f(r["chi_h0.005_err"]))
                zz.append(f"{f(r['tau_over_N']):g}:{a / b:.2f}({z:+.1f})")
        txt.append(f"N {N}: " + " ".join(zz))
    report("U14", "H2c linear window: chi_h(0.0025)/chi_h(0.005) per tau/N (z in brackets)", "report (2 sigma = linear)",
           "; ".join(txt), "report")


# ================================================================================================ cross-checks (U15, U16)
def test_U15():
    w = rows(os.path.join("..", "..", "17) Two Species Existing Data", "data", "TE37_fano_windows.csv"))
    txt, ok = [], True
    for case, tau in (("static", None), ("tau30", 30.0), ("tau120", 120.0)):
        sel = [r for r in w if r["N"] == "6" and r["dbeta_or_case"] == case]
        last = sel[-1]
        _, d1, d2 = G.derivatives(G.System(6, tau), G.CURRENTS["Jtot"])
        Fx = d2 / d1
        Fk, e = f(last["Ftot"]), f(last["Ftot_err"])
        ok &= abs(Fk - Fx) <= 2 * e
        txt.append(f"{case}: KMC {Fk:.4f} +- {e:.4f} (T_w {f(last['T_w']):g}) vs exact {Fx:.4f}")
    report("U15", "KMC Fano F_tot (stage-17 EX1, N = 6, largest window) vs exact lambda''(0)/lambda'(0) for J_tot",
           "within 2 sigma", "; ".join(txt), "pass" if ok else "FAIL")


def test_U16():
    k = P.ex1_activity()
    txt, ok = [], True
    for case, tau in (("static", None), ("tau30", 30.0), ("tau120", 120.0)):
        ax = G.periodic_state(G.System(6, tau))["a"]
        am, ae, n = k[case]
        rel = abs(am - ax) / ax
        ok &= rel <= 0.01
        txt.append(f"{case}: KMC {am:.5f} +- {ae:.5f} ({n} seeds) vs exact {ax:.5f} (rel {rel:.1e})")
    report("U16", "activity a = events/t_final (KMC, stage-17 EX1 N = 6; includes warm-up) vs exact period-averaged "
           "escape rate", "within 1 %", "; ".join(txt), "pass" if ok else "FAIL")


# ================================================================================================ reports (U17, U18)
def test_U17():
    path = os.path.join(DATA, "verdicts_physext.txt")
    if not os.path.exists(path):
        return report("U17", "hypothesis verdicts", "report", "verdicts_physext.txt missing", "not tested")
    report("U17", "verdicts H1a-H1d, H2a/H2b, H3a-H3c, H4b, H5 (numerical observations)", "report",
           " | ".join(l.strip() for l in open(path) if l.strip() and not l.startswith("#")), "report")


def test_U18():
    r = rows("P4c_area_fit.csv")
    if r is None:
        return report("U18", "P4c exponents", "report", "P4c_area_fit.csv missing", "not tested")
    report("U18", "P4c fit A = c omega^a dbeta^b (stage-15 SP1 square / SP3 sine, N = 100)", "report",
           "; ".join(f"{x['set']}: a = {f(x['a']):.3f} +- {f(x['a_err']):.3f}, b = {f(x['b']):.3f} +- {f(x['b_err']):.3f}, "
                     f"chi2/dof {f(x['chi2dof']):.2g}, n = {x['n']}" for x in r), "report")


CORE = (test_U1, test_U2, test_U3, test_U4, test_U5, test_U6, test_U9, test_U12)
LATE = (test_U7, test_U8, test_U10, test_U11, test_U13, test_U14, test_U15, test_U16, test_U17, test_U18)


def write_report():
    order = {f"U{i}": i for i in range(1, 19)}
    res = sorted(RESULTS, key=lambda r: order[r[0]])
    cnt = {v: sum(r[4] == v for r in res) for v in ("pass", "FAIL", "report", "not tested")}
    with open(os.path.join(DATA, "test_report_physext.md"), "w", encoding="utf-8", newline="\n") as fo:
        fo.write("# Stage 20 test report (test_physext.py)\n\n")
        fo.write(f"{cnt['pass']} pass / {cnt['FAIL']} fail / {cnt['report']} report / {cnt['not tested']} not tested\n\n")
        fo.write("| test | description | expected | measured | verdict |\n|---|---|---|---|---|\n")
        for tid, test, exp, meas, v in res:
            fo.write(f"| {tid} | {test} | {exp} | {str(meas).replace('|', '/')} | {v} |\n")
    print(f"{cnt['pass']} pass / {cnt['FAIL']} fail / {cnt['report']} report / {cnt['not tested']} not tested")


if __name__ == "__main__":
    mode = sys.argv[1] if len(sys.argv) > 1 else "all"
    os.makedirs(os.path.join(DATA, "tests"), exist_ok=True)
    tests = CORE if mode == "core" else CORE + LATE
    for t in tests:
        t()
    write_report()
