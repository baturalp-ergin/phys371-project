"""test_fokkerplanck.py - stage 12 tests ([FP] Part E), report data/test_report_fokkerplanck.md.

Step 1 of [FP] Part I: F1-F5, F7-F12 (with F8a, F12b, F12c), F33.
Step 2: F6, F13-F20, F36-F38 (read the FK1-FK3 runs and the stage-8 R1 files in place).
Step 3: F14b (long-lag KM), F21-F32 (driven models micro / coarse, C0 / C1, stochastic versions); F16 and F17 extended.
Kinds: exact (identity to round-off), conv, xcheck (Part F prototype values; a failure means one of
the two codes is wrong: report both, never tune), sanity, report (no pass/fail).

  python test_fokkerplanck.py --step 3     all tests of steps 1-3, writes the report
  python test_fokkerplanck.py F4 F7        only these tests, printed, no report written
"""

import importlib.util
import math
import os
import platform
import re
import sys
import time

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))


def load(name, path):
    spec = importlib.util.spec_from_file_location(name, path)
    module = importlib.util.module_from_spec(spec)
    sys.modules[name] = module
    spec.loader.exec_module(module)
    return module


FP = load("fokkerplanck", os.path.join(HERE, "fokkerplanck.py"))
REPORT = os.path.join(FP.DATA, "test_report_fokkerplanck.md")
ROWS = []


def report(test, kind, what, expected, measured, ok):
    """One row; ok = True / False, or None for a 'report' row."""
    verdict = "report" if ok is None else ("pass" if ok else "FAIL")
    ROWS.append((test, kind, what, expected, measured, verdict))
    print(f"{test:5s} {kind:7s} {verdict:6s} {what} | expected {expected} | measured {measured}")


# =============================================================================
# Synthetic C0-like chain (the measured A, B only exist after step 2): CP structure, smooth, N = 200
# =============================================================================

N_SYN = 200


def syn_chain(N=N_SYN):
    """First-half drift A_b(d) = A_0(d) + dA(d), B_b(d); second half by CP: A(d) -> -A_b(-d), B(d) -> B_b(-d)."""
    d = np.arange(-N, N + 1, dtype=float)
    B = 0.12 + 0.08 * (1.0 - (d / N) ** 2)
    A0 = -0.02 * np.tanh(d / 40.0)                       # restoring: one well, relaxation ~ 2e3 (gap 5 % at tau = 100)
    dA = 0.05 * (1.0 - (d / N) ** 2)
    first = FP.banded_generator(*FP.rates_from_AB(A0 + dA, B))
    second = FP.banded_generator(*FP.rates_from_AB(-(A0 + dA)[::-1], B[::-1]))
    return d, first, second


def exact_phases(first, second, tau):
    """Exact periodic state and P(t_i), i = 0..99 (dense expm)."""
    M = FP.monodromy_expm(first, second, tau)
    p0, _, gap = FP.eigvec_one(M)
    e1 = FP.expm(FP.dense_generator(first) * (tau / FP.K_PHASE))
    e2 = FP.expm(FP.dense_generator(second) * (tau / FP.K_PHASE))
    P, p = [], p0.copy()
    for i in range(FP.K_PHASE):
        P.append(p.copy())
        p = (e1 if i < FP.K_PHASE // 2 else e2) @ p
    return p0, np.array(P)


# =============================================================================
# E.1 solver
# =============================================================================

def test_F1():
    d, first, second = syn_chain()
    cs = max(np.abs(FP.dense_generator(ab).sum(axis=0)).max() for ab in (first, second))
    report("F1", "exact", "generator columns sum to 0 (synthetic C0 chain, N = 200, both halves)", "<= 1e-15",
           f"{cs:.1e}", cs <= 1e-15)
    rng = np.random.default_rng(1)
    p = rng.random(len(d))
    p /= p.sum()
    st = FP.CNStep(first, 1.0)
    for _ in range(10000):
        p = st(p)
    err = abs(p.sum() - 1.0)
    report("F1", "exact", "sum P conserved over 10^4 CN steps (dt = 1)", "<= 1e-13", f"{err:.1e}", err <= 1e-13)
    # sensitivity: the zero-flux ends are enforced
    try:
        FP.banded_generator(np.ones(5), np.ones(5))
        opened = False
    except ValueError:
        opened = True
    report("F1", "exact", "open ends (wp[-1] != 0) refused by banded_generator", "refused", "refused" if opened else "ACCEPTED", opened)


def test_F2():
    d, first, second = syn_chain()
    worst = 0.0
    for tau in (100.0, 1000.0, 1e4):
        gen = FP.square_gen(first, second, tau)
        p0, _ = exact_phases(first, second, tau)
        delta = np.zeros(len(d))
        delta[len(d) // 2] = 1.0
        for start in (p0, delta):
            _, rec = FP.cn_period(gen, tau, start, record=True)
            worst = min(worst, rec.min(), FP.cn_period(gen, tau, start).min())
    rmax = max(np.max(-ab[1]) for ab in (first, second))
    report("F2", "exact", "min P over every phase point after a period (CN, dt = tau/(100 k) <= 1), "
           "tau = 100, 1000, 10^4, from the periodic state and from a delta at d = 0", ">= -1e-14",
           f"{worst:.1e}", worst >= -1e-14)
    report("F2", "report", "CN positivity bound dt/2 max(w+ + w-) <= 1 for the largest step used (dt = 1)", "<= 1",
           f"{0.5 * rmax:.3f}", None)


def test_F3():
    rng = np.random.default_rng(2)
    n = 60
    wp, wm = rng.uniform(0.1, 1.5, n), rng.uniform(0.1, 1.5, n)
    wp[-1] = 0.0
    wm[0] = 0.0
    ab = FP.banded_generator(wp, wm)
    pc, pn = FP.stationary_closed(wp, wm), FP.stationary_null(ab)
    err = np.abs(pc - pn).max()
    resid = np.abs(FP.band_mul(ab, pc)).max()
    report("F3", "exact", "stationary state of a random chain (n = 60): closed form P_{d+1}/P_d = w+_d/w-_{d+1} vs null "
           "space of Q", "<= 1e-12", f"{err:.1e} (|Q P| {resid:.1e})", err <= 1e-12)
    d = np.arange(-N_SYN, N_SYN + 1, dtype=float)
    wp2, wm2 = FP.rates_from_AB(0.04 * np.tanh(d / 20.0), 0.15 + 0 * d)          # stiff: P spans 1e-22
    ab2 = FP.banded_generator(wp2, wm2)
    pc2, pn2 = FP.stationary_closed(wp2, wm2), FP.stationary_null(ab2)
    res_c = np.abs(FP.band_mul(ab2, pc2)).max() / pc2.max()
    res_n = np.abs(FP.band_mul(ab2, pn2)).max() / pc2.max()
    report("F3", "exact", "stiff tanh-drift chain (401 states, P spans 2e-22): residual |Q P|_max / P_max of the closed form",
           "<= 1e-15", f"{res_c:.1e}", res_c <= 1e-15)
    report("F3", "report", "same chain: closed form vs the lstsq null space (the independent route; it is the less accurate one "
           "here: residual |Q P|/P_max 1.8e-13 and negative entries, from the condition of Q)", "difference <= 1e-12 (fails; see text)",
           f"max|diff|/P_max {np.abs(pc2 - pn2).max() / pc2.max():.1e}; lstsq residual {res_n:.1e}; min lstsq entry {pn2.min():.1e}", None)
    wp3, wm3 = FP.rates_from_AB(-0.02 * np.tanh(d / 40.0), 0.15 + 0 * d)          # the restoring chain of F4/F5
    pc3, pn3 = FP.stationary_closed(wp3, wm3), FP.stationary_null(FP.banded_generator(wp3, wm3))
    e3 = np.abs(pc3 - pn3).max() / pc3.max()
    report("F3", "exact", "restoring tanh-drift chain (401 states, P spans 1e-10): closed form vs null space, relative to the maximum",
           "<= 1e-11", f"{e3:.1e}", e3 <= 1e-11)


def one_norm(a, b):
    return float(np.abs(a - b).sum())


def test_F4():
    d, first, second = syn_chain()
    cases = {100.0: (1, 2, 4, 8), 1000.0: (1, 2, 4), 1e4: (1, 2)}
    for tau, kms in cases.items():
        p0, Pe = exact_phases(first, second, tau)
        gen = FP.square_gen(first, second, tau)
        errs, dts, dbar = [], [], []
        _, ve = FP.spread_d(Pe, d)
        ref = math.sqrt(ve.mean())
        for km in kms:
            _, rec = FP.cn_period(gen, tau, p0, kmult=km, record=True)
            errs.append(float(np.abs(rec - Pe).sum(axis=1).max()))
            dts.append(FP.period_grid(tau, FP.DT_MAX, km)[1])
            _, vc = FP.spread_d(rec, d)
            dbar.append(abs(math.sqrt(vc.mean()) - ref) / ref)
        orders = [math.log(errs[i] / errs[i + 1]) / math.log(dts[i] / dts[i + 1]) for i in range(len(kms) - 1)]
        ok_order = all(abs(o - 2.0) <= 0.2 for o in orders)
        report("F4", "conv", f"CN vs dense expm over one period, tau = {tau:g}: max over phases of ||P_CN - P_exact||_1 "
               f"for dt = {', '.join(f'{x:g}' for x in dts)}", "order 2 +- 0.2",
               f"errors {', '.join(f'{e:.1e}' for e in errs)}; order {', '.join(f'{o:.2f}' for o in orders)}", ok_order)
        report("F4", "conv", f"tau = {tau:g}: relative error of the spread Dbar_d = sqrt(mean_i Var d(t_i)) at dt_max = 1 "
               f"(spread of d, the A.4 mapping to n1, n2 is step 3)", "<= 1e-6", f"{dbar[0]:.1e} (dt = {dts[0]:g})", dbar[0] <= 1e-6)
    # sensitivity demonstration 3: the drive switches 0.6 steps late, so one whole step uses the wrong generator
    tau = 1000.0
    p0, Pe = exact_phases(first, second, tau)
    errs = []
    for km in (1, 2, 4):
        dt = FP.period_grid(tau, FP.DT_MAX, km)[1]
        gen_bad = lambda t, dt=dt: first if (t % tau) < 0.5 * tau + 0.6 * dt else second
        _, rec = FP.cn_period(gen_bad, tau, p0, kmult=km, record=True)
        errs.append(float(np.abs(rec - Pe).sum(axis=1).max()))
    report("F4", "report", "sensitivity (3): switch 0.6 steps late (one step straddles it): error vs dt, tau = 1000, dt = 1, 0.5, 0.25",
           "order drops to 1", f"errors {', '.join(f'{e:.1e}' for e in errs)}; order "
           f"{math.log(errs[0] / errs[1]) / math.log(2):.2f}, {math.log(errs[1] / errs[2]) / math.log(2):.2f}", None)


def test_F5():
    d, first, second = syn_chain()
    n = len(d)
    avg = FP.stationary_closed(0.5 * (first[2] + second[2]), 0.5 * (first[0] + second[0]))   # time-averaged chain
    for tau in (100.0, 1000.0, 1e4):
        Q1, Q2 = FP.dense_generator(first), FP.dense_generator(second)
        E1, E2 = FP.expm(Q1 * 0.5 * tau), FP.expm(Q2 * 0.5 * tau)
        M = E2 @ E1
        pe, _, gap = FP.eigvec_one(M)
        pg, mv, res = FP.periodic_gmres(lambda p: E2 @ (E1 @ p), avg)
        err = one_norm(pg, pe)
        report("F5", "exact", f"GMRES periodic state (exact one-period map, matrix-free) = dense-monodromy eigenvector, "
               f"tau = {tau:g}", "<= 1e-10", f"{err:.1e} ({mv} matvecs, residual {res:.1e}, gap {gap:.2e})", err <= 1e-10)
    for tau in (100.0, 1000.0):
        gen = FP.square_gen(first, second, tau)
        apply_M = lambda p: FP.cn_period(gen, tau, p)
        pg, mv, res = FP.periodic_gmres(apply_M, avg)
        Mcn = FP.monodromy_apply(apply_M, n)
        pc, _, _ = FP.eigvec_one(Mcn)
        err = one_norm(pg, pc)
        report("F5", "exact", f"GMRES periodic state of the CN map = eigenvector of its dense matrix, tau = {tau:g}",
               "<= 1e-10", f"{err:.1e} ({mv} matvecs, residual {res:.1e})", err <= 1e-10)


# =============================================================================
# E.2 walker (E42)
# =============================================================================

def test_F7():
    worst, rows = 0.0, []
    for (v, ton), ref in FP.PART_F.items():
        r = FP.walker_periodic(FP.WALKER_L, FP.WALKER_D, v, ton * FP.WALKER_L)
        val = (r["amplitude"], r["x0"], r["xhalf"])
        dif = [abs(a - b) for a, b in zip(val, ref)]
        worst = max(worst, max(dif))
        report("F7", "xcheck", f"walker L = 200, D = 0.4855, v = {v}, tau/N = {ton:g}: amplitude, <x>(0), <x>(tau/2) "
               f"[Part F prototype | ours]", "1e-3 absolute (prototype values have 4 decimals)",
               f"{ref[0]:.4f} | {val[0]:.6f};  {ref[1]:.4f} | {val[1]:.6f};  {ref[2]:.4f} | {val[2]:.6f}  "
               f"(max diff {max(dif):.1e})", max(dif) <= 1e-3)
    report("F7", "report", "largest difference over the 14 rows and 3 values", "", f"{worst:.1e}", None)


def test_F8():
    path = os.path.join(FP.DATA, "TF3b_walker_continuum.csv")
    rows = [l.strip().split(",") for l in open(path, encoding="utf-8") if not l.startswith("#")][1:]
    data = {(int(r[0]), float(r[1])): [float(x) for x in r[2:]] for r in rows}
    # live recomputation of the L = 200 rows (the L = 800 rows are the 20-minute part of the run)
    worst = 0.0
    for ton in FP.CONT_TON:
        c = FP.fw_continuum_point((200, ton))
        worst = max(worst, abs(c[2] - data[(200, ton)][0]), abs(c[3] - data[(200, ton)][1]))
    report("F8", "exact", "TF3b rows L = 200 recomputed live: discrete and continuum amplitude", "<= 1e-6", f"{worst:.1e}", worst <= 1e-6)
    ok_all = True
    for ton in FP.CONT_TON:
        rel = {L: abs(data[(L, ton)][0] - data[(L, ton)][1]) / L for L in FP.CONT_L}
        ok = rel[800] < rel[200]
        ok_all &= ok
        report("F8", "conv", f"discrete vs continuum walker, tau/N = {ton:g}: |A_discrete - A_continuum| / L "
               f"[A_disc, A_cont at L = 200 | 800]", "decreasing with L",
               f"200: {data[(200, ton)][0]:.4f}, {data[(200, ton)][1]:.4f} -> {rel[200]:.2e};  "
               f"800: {data[(800, ton)][0]:.4f}, {data[(800, ton)][1]:.4f} -> {rel[800]:.2e}", ok)
    # F8a: the eigenfunction series against the refinement route where the series is conditioned (v L / D = 8)
    v2 = 0.02
    for ton in FP.CONT_TON:
        s = FP.walker_series(200, FP.WALKER_D, v2, ton * 200)
        c = FP.walker_continuum(200, FP.WALKER_D, v2, ton * 200)
        rel = abs(s["amplitude"] - c["amplitude"]) / c["amplitude"]
        report("F8a", "conv", f"eigenfunction series vs lattice refinement (v = {v2}, v L / D = {v2 * 200 / FP.WALKER_D:.1f}, "
               f"tau/N = {ton:g}) amplitude [series | refinement]", "relative difference <= 1e-5",
               f"{s['amplitude']:.8f} | {c['amplitude']:.8f} (rel {rel:.1e})", rel <= 1e-5)


def test_F9():
    ok_all, notes = True, []
    for v in FP.WALKER_V:
        amps = []
        for ton in FP.walker_grid():
            amps.append(FP.walker_periodic(FP.WALKER_L, FP.WALKER_D, v, ton * FP.WALKER_L)["amplitude"])
        amps = np.array(amps)
        dmin = float(np.diff(amps).min())
        ok = dmin >= -1e-8                     # the saturated plateau is constant to round-off (gap of the map ~ 1e-13)
        ok_all &= ok
        notes.append(f"v = {v}: min step {dmin:.2e}, {len(amps)} points, saturates at {amps[-1]:.4f}")
    report("F9", "exact", "walker amplitude monotone in tau on the FW grid (46 points per v)", "non-decreasing (to -1e-8: round-off on the saturated plateau)",
           "; ".join(notes), ok_all)


# =============================================================================
# E.3 thesis model (E5)
# =============================================================================

F10_POINTS = [(0.08, 0.6), (0.08, 1.6), (0.2, 0.7), (0.5, 1.0), (1.0, 1.3)]


def test_F10():
    k, dh = FP.THESIS_PARAMS["kappa"], FP.THESIS_PARAMS["dif_hat"]
    worst = 0.0
    for r, lam in F10_POINTS:
        a = FP.thesis_period(r, lam, k, dh, FP.THESIS_EPS)
        b = FP.thesis_period(r, lam, k, dh, 2 * FP.THESIS_EPS)
        for q in ("C", "S"):
            x, y = a[q] / FP.THESIS_EPS, b[q] / (2 * FP.THESIS_EPS)
            worst = max(worst, abs(x - y) / max(abs(x), 1e-300))
    report("F10", "conv", f"linear response: C/eps and S/eps at eps = {FP.THESIS_EPS:g} and {2 * FP.THESIS_EPS:g}, 5 points "
           f"(x0/L, lambda) = {F10_POINTS}", "within 1e-3 relative", f"{worst:.1e}", worst <= 1e-3)
    r, lam = 0.08, 0.6
    vals = [FP.thesis_period(r, lam, k, dh, FP.THESIS_EPS, steps=s) for s in (200, 400, 800)]
    dC = [abs(vals[i]["C"] - vals[i + 1]["C"]) / FP.THESIS_EPS for i in range(2)]
    report("F10", "report", f"CN steps per period 200, 400, 800 at (0.08, 0.6): change of C/eps", "order 2 (ratio 4)",
           f"{dC[0]:.2e}, {dC[1]:.2e} (ratio {dC[0] / dC[1]:.2f})", None)


def test_F11():
    k = FP.THESIS_PARAMS["kappa"]
    worst = 0.0
    for r in FP.X0_OVER_L:
        z, h = FP.thesis_mesh(r)
        p = FP.thesis_static(r, k)
        pb = np.exp(-k * FP.thesis_potential(z, r))
        pb /= pb.sum()
        worst = max(worst, float(np.max(np.abs(p - pb) / pb)))
    report("F11", "exact", "static solution of the discretised model = Boltzmann exp(-Gamma V / Dif) on the mesh, "
           "x0/L = 0.08, 0.2, 0.5, 1 (max relative difference)", "<= 1e-10", f"{worst:.1e}", worst <= 1e-10)


def lin_curves(r):
    k, dh = FP.THESIS_PARAMS["kappa"], FP.THESIS_PARAMS["dif_hat"]
    CS = np.array([FP.thesis_linear_response(r, lam, k, dh) for lam in FP.LAMBDAS])
    return CS[:, 0], CS[:, 1]


def test_F12():
    k, dh = FP.THESIS_PARAMS["kappa"], FP.THESIS_PARAMS["dif_hat"]
    lam = FP.LAMBDAS
    amp = {}
    for r in FP.X0_OVER_L:
        C, S = lin_curves(r)
        amp[r] = float(np.max(np.hypot(C, S)))
        eS = [f"{a:.2f}" for a, b in FP.extrema_xy(S, lam)]
        eC = [f"{a:.2f}" for a, b in FP.extrema_xy(C, lam)]
        report("F12", "report", f"x0/L = {r:g}: extrema positions of S and C against lambda (per unit eps); "
               f"S(1.8), C(1.8)", "[YT] Fig. 4.1 qualitatively (crop in Ref Figures)",
               f"S extrema at {', '.join(eS)}; C extrema at {', '.join(eC)}; S(1.8) {S[-1]:.4f}, C(1.8) {C[-1]:.4f}", None)
    C, S = lin_curves(0.08)
    report("F12", "report", f"x0/L = 0.08: point A (S minimum) and the C maximum below lambda = 1.2; point B (lambda = 1.6)",
           "A near 0.6 (fitted), B on the monotone rise of S",
           f"S minimum at lambda {FP.peak(S, lam, -1):.3f}; C maximum at {FP.peak(C, lam, +1):.3f}; "
           f"at 1.6: S {S[np.argmin(abs(lam - 1.6))]:.4f}, C {C[np.argmin(abs(lam - 1.6))]:.4f} (B is not an extremum in the thesis crop either)", None)
    report("F12", "report", "max over lambda of sqrt(C^2 + S^2) per unit eps against x0/L (amplitude grows as x0/L falls?)",
           "increasing as x0/L falls (thesis scales: 0.02, 0.1, 0.15, 0.1+)",
           ", ".join(f"x0/L = {r:g}: {a:.4f}" for r, a in amp.items()), None)
    report("F12", "report", "Gamma, Dif, eps are not given in [YT]; chosen to match Fig. 4.1 (documented fit, TF6b_thesis_fit.csv)",
           "kappa = Gamma/Dif, dif_hat = D/(v L)", f"kappa = {k:g}, dif_hat = {dh:g}; eps = {FP.THESIS_EPS:g} (linear response, so the "
           f"amplitudes are per unit eps; the thesis chose eps for MC-sized responses)", None)
    best, rows = FP.fit_thesis()
    ok = abs(best[0] - k) < 1e-5 and abs(best[1] - dh) < 1e-5
    report("F12c", "sanity", "the scan of A.6 over the stored grid returns the stored THESIS_PARAMS", "identical",
           f"scan best kappa {best[0]:g}, dif_hat {best[1]:g}, score {best[4]:.4f}", ok)
    # F12b: frequency-domain linear response vs the time-stepped model (extra report row)
    rows12b = []
    for r, la in F10_POINTS:
        C1, S1 = FP.thesis_linear_response(r, la, k, dh)
        t = FP.thesis_period(r, la, k, dh, FP.THESIS_EPS)
        rows12b.append((abs(t["C"] / FP.THESIS_EPS - C1) / abs(C1), abs(t["S"] / FP.THESIS_EPS - S1) / abs(S1)))
    report("F12b", "report", "linear response (frequency domain, exact for the mesh) vs time-stepped CN (eps = 1e-3, 400 steps), "
           "relative difference of C and S at the 5 points of F10", "CN error O(dtheta^2), about 1e-5",
           "; ".join(f"({r:g}, {la:g}): {a:.1e}, {b:.1e}" for (r, la), (a, b) in zip(F10_POINTS, rows12b)), None)


# =============================================================================
# E.4 KMC input and Kramers-Moyal (step 2)
# =============================================================================

_S2 = {}


def S2():
    """The step-2 analysis (KM of FK1-FK3, P(d), plateaus, x(d), flips, R1 read in place), computed once."""
    if not _S2:
        _S2.update(FP.step2())
    return _S2


def good(lab):
    return S2()["km"][lab][0]["n"][0] >= FP.MIN_SAMPLES


def test_F6():
    s = S2()
    r1, c1 = FP.km_all(width=1)
    st1 = {lab: (FP.on_states(fil["A"], c1), FP.on_states(fil["B"], c1)) for lab, (est, fil) in r1.items()}
    rows = []
    for tau in (1000.0, 2000.0, 5000.0):
        a, ca = FP.c0_spread(s["st"]["b0.1"][0], s["st"]["0"][1], tau)
        b, cb = FP.c0_spread(st1["b0.1"][0], st1["0"][1], tau)
        rows.append(f"tau {tau:g}: {a:.3f} (width 2) vs {b:.3f} (width 1), change {(b - a) / a:+.2%}"
                    + (f" [clipped |A| > 2B: {ca}, {cb}]" if ca or cb else ""))
    report("F6", "report", "coarse-graining of the KM bins: spread of d of model C0 (A_b from FK2 db = 0.1, B0 from FK1, "
           "dense expm) with bins of width 2 vs 1", "relative change", "; ".join(rows), None)


def test_F13():
    s = S2()
    P1, E1 = s["P_fk1"], s["E_fk1"]
    P8, E8, _, n8 = s["r1"][0.275]
    sel = (P1 > 0) & (P8 > 0) & (E1 > 0) & (E8 > 0)
    chi = np.sum((P1[sel] - P8[sel]) ** 2 / (E1[sel] ** 2 + E8[sel] ** 2))
    dof = int(sel.sum())
    report("F13", "sanity", f"FK1 P(d) (8 seeds x 2e6) vs projection of stage-8 R1 p(n1, n2) at beta = 0.275 ({n8} seeds x 2e7), "
           "seed-scatter errors, every d sampled by both", "chi^2/dof <= 2", f"{chi / dof:.2f} ({dof} d values)", chi / dof <= 2)


def test_F14():
    s = S2()
    est = s["km"]["0"][0]
    c = s["centre"]
    rows = []
    for dc in (0.0, 19.5, 59.5, 99.5, 119.5, 139.5):
        k = int(np.argmin(np.abs(c - dc)))
        rows.append(f"d = {dc:g}: A {', '.join(f'{x:+.4f}' for x in est['A_lag'][:, k])} -> {est['A'][k]:+.4f} "
                    f"(slope {est['A_slope'][k]:+.1e}); B {', '.join(f'{x:.4f}' for x in est['B_lag'][:, k])} -> "
                    f"{est['B'][k]:.4f} (slope {est['B_slope'][k]:+.1e})")
    report("F14", "report", "FK1 KM coefficients at lags 1, 2, 4, 8 and the extrapolation to dt -> 0 (fit over 1, 2, 4)",
           "table", " / ".join(rows), None)
    allB, slopes = [], []
    for lab, (est, fil) in s["km"].items():
        g = good(lab)
        allB.append(float(np.min(est["B_lag"][:, g])))
        slopes.append(f"{lab} {np.median(est['B_slope'][g] / est['B'][g]):+.3f}")
    report("F14", "sanity", "B > 0 at every lag in every well-sampled bin, all 7 sets", "B > 0", f"min B {min(allB):.4f}", min(allB) > 0)
    report("F14", "report", "median relative B slope per unit lag (dB/dt / B; non-Markovian memory) per set", "",
           ", ".join(slopes), None)


def test_F15():
    s = S2()
    est = s["km"]["0"][0]
    g = good("0")
    nb = len(g)
    m = np.arange(nb)[::-1]
    sel = g & g[m] & (np.arange(nb) > nb // 2)
    zA = (est["A"][sel] + est["A"][m][sel]) / np.hypot(est["A_err"][sel], est["A_err"][m][sel])
    zB = (est["B"][sel] - est["B"][m][sel]) / np.hypot(est["B_err"][sel], est["B_err"][m][sel])
    fA, fB = np.mean(np.abs(zA) <= 2), np.mean(np.abs(zB) <= 2)
    report("F15", "sanity", f"CP of FK1: A0(-d) = -A0(d), B0(-d) = B0(d), {int(sel.sum())} pairs of well-sampled bins",
           ">= 90 % within 2 sigma", f"A {fA:.0%}, B {fB:.0%} (max |z| A {np.max(np.abs(zA)):.1f}, B {np.max(np.abs(zB)):.1f})",
           fA >= 0.9 and fB >= 0.9)


def leg_bins(s, lab="0"):
    """Bins on the n1 > n2 leg: centre > 0, a shock inside [0, N] at the bin centre, well sampled."""
    c = s["centre"]
    xin = np.interp(c, np.arange(-FP.N_FK, FP.N_FK + 1), np.nan_to_num(s["x_in"], nan=-1.0))
    return (c > 0) & (xin > 0) & good(lab)


def test_F18():
    s = S2()
    pl = s["plateaus"]
    w = FP.dwt_leg(pl["rho_minus"][0], pl["rho_plus"][0])
    est = s["km"]["0"][0]
    sel = leg_bins(s)
    c = s["centre"][sel]
    A, B = est["A"][sel], est["B"][sel]
    wA = 1.0 / est["A_err"][sel] ** 2
    Am = float(np.sum(wA * A) / np.sum(wA))
    report("F18", "report", f"DWT on the leg with FK1 plateaus: V = {w['V']:+.4f}, D = {w['D']:.4f}, drho = {w['drho']:.4f}; "
           f"A_DWT = -drho V, B_DWT = drho^2 D vs the FK1 KM coefficients on the leg bins d = {c.min():g}..{c.max():g}",
           "links to [MF] M26 (factor about 20 there)",
           f"A_DWT {w['A']:+.4f} vs A0 weighted mean {Am:+.4f} (range {A.min():+.4f}..{A.max():+.4f}); "
           f"B_DWT {w['B']:.4f} vs B0 mean {B.mean():.4f} (ratio B0/B_DWT {B.mean() / w['B']:.2f})", None)
    d = np.arange(-FP.N_FK, FP.N_FK + 1)
    leg = (d >= c.min()) & (d <= c.max())
    sx = np.polyfit(d[leg], s["x"][leg], 1)[0]
    sn = np.polyfit(d[leg], s["n1_d"][leg], 1)[0]
    report("F18", "report", "the DWT map d <-> shock position checked on x(d) (C.4): change of d per site of shock motion "
           "1/|dx/dd| against drho (n2 constant on the leg if d n1/dd = 1)", "", f"1/|dx/dd| {1 / abs(sx):.4f} vs drho "
           f"{w['drho']:.4f}; d<n1|d>/dd {sn:.3f}", None)
    eb = s["km"]["b0.1"][0]
    selb = leg_bins(s, "b0.1")
    Ab = eb["A"][selb]
    Adwt = w["drho"] * FP.V_QS[0.1]
    report("F18", "report", "first-half rates db = 0.1 (FK2): A_b on the leg bins vs the DWT drift drho V_QS (V_QS = 0.17646, "
           "[MF] Part F; drho of FK1)", "", f"A_DWT,b {Adwt:+.4f} vs A_b mean {Ab.mean():+.4f} (range {Ab.min():+.4f}..{Ab.max():+.4f}, "
           f"ratio {Ab.mean() / Adwt:.2f})", None)


def test_F19():
    pl = S2()["plateaus"]
    rm, rp = pl["rho_minus"], pl["rho_plus"]
    report("F19", "report", "FK1 plateaus at N = 200, beta = 0.275 (n1 > n2 conditioned profiles, sites 21-50 and 151-180, "
           "n1 = 90-120) vs mean field alpha1* = 0.3024, 1 - beta = 0.725", "with sigma",
           f"rho- {rm[0]:.5f} +- {rm[1]:.5f} (MF 0.3024, diff {(rm[0] - 0.3024) / rm[1]:+.1f} sigma); "
           f"rho+ {rp[0]:.5f} +- {rp[1]:.5f} (MF 0.725, diff {(rp[0] - 0.725) / rp[1]:+.1f} sigma)", None)


def test_F20():
    s = S2()
    A0 = s["km"]["0"][0]["A"]
    for db in ("0.1", "0.05"):
        g = good("0") & good("b" + db) & good("R" + db) & good("L" + db)
        k = {lab: s["km"][lab][0]["A"][g] for lab in ("b" + db, "R" + db, "L" + db)}
        dAb = k["b" + db] - A0[g]
        dsum = (k["R" + db] - A0[g]) + (k["L" + db] - A0[g])
        rel = math.sqrt(np.mean((dsum - dAb) ** 2) / np.mean(dAb ** 2))
        e = {lab: s["km"][lab][0]["A_err"][g] for lab in ("0", "b" + db, "R" + db, "L" + db)}
        sig2 = e["b" + db] ** 2 + e["R" + db] ** 2 + e["L" + db] ** 2 + e["0"] ** 2      # dsum - dAb = A_R + A_L - A_b - A_0
        chi = float(np.mean((dsum - dAb) ** 2 / sig2))
        report("F20", "report", f"additivity at db = {db}: dA_R + dA_L vs dA_b over {int(g.sum())} bins well sampled in all four sets",
               "rms relative difference; chi^2/dof", f"{rel:.2f} (rms dA_b {math.sqrt(np.mean(dAb ** 2)):.4f}); chi^2/dof {chi:.1f}", None)


def test_F36():
    s = S2()
    B0 = s["km"]["0"][0]["B"]
    rows, worst = [], 0.0
    for lab in ("b0.1", "b0.05", "R0.1", "L0.1", "R0.05", "L0.05"):
        g = good("0") & good(lab)
        Bb = s["km"][lab][0]["B"][g]
        rel = math.sqrt(np.mean(((Bb - B0[g]) / B0[g]) ** 2))
        sig = np.hypot(s["km"][lab][0]["B_err"][g], s["km"]["0"][0]["B_err"][g])
        chi = float(np.mean(((Bb - B0[g]) / sig) ** 2))
        mean_rel = float(np.mean((Bb - B0[g]) / B0[g]))
        worst = max(worst, rel) if lab.startswith("b") else worst
        rows.append(f"{lab} {rel:.1%} (mean {mean_rel:+.1%}, chi^2/dof {chi:.1f}, {int(g.sum())} bins)")
    report("F36", "report", "drive dependence of B: rms relative difference B_set vs B0 over the bins well sampled in both",
           "if > 5 % (first-half sets b): use B_s(t) in C0/C1", "; ".join(rows) + f" -> {'B_s(t) needed' if worst > 0.05 else 'B0 kept'}", None)


def test_F37():
    s = S2()
    rows = []
    d = np.arange(-FP.N_FK, FP.N_FK + 1)
    for b in FP.R1_BETAS:
        P, E, _, n = s["r1"][b]
        U, Ue = FP.neg_log(P, E)
        k0 = FP.N_FK
        um = np.nanargmin(np.where(d > 0, U, np.nan))
        rows.append(f"beta {b:g}: U(0) - U_min {U[k0]:.2f} (min at d = {d[um]}), U range over |d| <= 100 "
                    f"{np.nanmax(U[np.abs(d) <= 100]) - np.nanmin(U[np.abs(d) <= 100]):.2f}")
    for lab, b1, b2, db, kind in FP.RELAX_SETS["FK2"]:
        P, E, nr = s["fk2"][lab]
        U, _ = FP.neg_log(P, E)
        rows.append(f"FK2 {lab}: minimum at d = {d[np.nanargmin(U)]}, mean d {P @ d:.1f} ({nr} runs, t >= {FP.FK2_LATE_T:g})")
    report("F37", "report", "landscape U(d) = -ln P(d) from R1 (N = 200) and the tilted FK2 sets (figure TF1)", "", "; ".join(rows), None)


def test_F38():
    s = S2()
    A0, B0, Ae, _ = s["st"]["0"]
    Phi, Phe = FP.quasi_potential(A0, B0, Ae)
    U, Ue = FP.neg_log(s["P_fk1"], s["E_fk1"])
    d = np.arange(-FP.N_FK, FP.N_FK + 1)
    sel = np.isfinite(U) & (s["P_fk1"] > 1e-5)
    off = np.mean(U[sel] - Phi[sel])
    r = U[sel] - Phi[sel] - off
    chi = np.sum(r ** 2 / (Ue[sel] ** 2 + Phe[sel] ** 2)) / (sel.sum() - 1)
    report("F38", "report", "quasi-potential Phi(d) = -int A0/B0 dd + ln B0 vs U(d) = -ln P_FK1(d) at beta = 0.275, after a "
           f"constant shift, over {int(sel.sum())} d values with P > 1e-5", "same function within errors?",
           f"rms difference {np.sqrt(np.mean(r ** 2)):.3f}, max {np.max(np.abs(r)):.3f} (at d = {d[sel][np.argmax(np.abs(r))]}); "
           f"chi^2/dof {chi:.2f} with both errors", None)



# =============================================================================
# E.4 (step 3) long-lag KM, variants; E.5 driven models; E.6 stochastic versions
# =============================================================================

_S3 = {}


def S3():
    """Step-3 inputs (long-lag KM, coarse lag, variants, S statistics, model arrays) and the FC0 / FC1 curves."""
    if not _S3:
        _S3.update(FP.step3_inputs(s2=S2()))
        _S3["fc"] = FP.read_fc()
        _S3["pinfo"] = {}
    return _S3


def phases(kind, variant, db, tau, **kw):
    """P(d, t_i) of C0 (exact, dense) or C1 (CN + GMRES) for one variant."""
    arr = S3()["arrs"][(variant, db)]
    P0, _ = FP.c0_phases(arr, tau)
    if kind == "C0":
        return P0
    return FP.c1_phases(arr, tau, P0[0], **kw)[0]


def state_AB(variant):
    """A0, B0 on the states for one variant (the CP-symmetrised static pair used by the models)."""
    s = S3()
    A0 = FP.on_states(s["vbs"][variant]["0"]["A"], s["centre"])
    B0 = FP.on_states(s["vbs"][variant]["0"]["B"], s["centre"])
    return 0.5 * (A0 - A0[::-1]), 0.5 * (B0 + B0[::-1])


def test_F14b():
    s = S3()
    c, res = s["centre"], s["res_long"]
    lags = FP.LONG_LAGS
    dts = []
    for lab in ("0", "b0.1"):
        e = res[lab]
        for dc in (0.5, 39.5, 79.5, 119.5):
            k = int(np.argmin(np.abs(c - dc)))
            dts.append(f"{lab} d = {dc:g}: B " + " ".join(f"{x:.3f}" for x in e["B_lag"][:, k]) + "; A "
                       + " ".join(f"{x:+.3f}" for x in e["A_lag"][:, k]))
    report("F14b", "report", "long-lag KM table at the step-2 d values, lags " + ", ".join(str(L) for L in lags)
           + " (data/TF2d_km_longlags.csv)", "table", " / ".join(dts), None)
    rows = []
    for lab, e in res.items():
        g = (e["n"][0] >= FP.MIN_SAMPLES) & (np.abs(c) < 100)
        Bm = [float(np.nanmedian(e["B_lag"][i][g])) for i in range(len(lags))]
        rows.append(f"{lab}: " + " ".join(f"{x:.3f}" for x in Bm))
    report("F14b", "report", "median B(lag) over the well-sampled bins |d| < 100, every set", "", "; ".join(rows), None)
    chg = s["B_change"]
    report("F14b", "report", f"coarse lag: smallest lag after which the FK1 median B changes < {FP.PLATEAU_TOL:.0%} per doubling "
           "(decision 1)", "plateau exists up to lag 512",
           f"dt_c = {s['dt_c']}; changes per doubling " + ", ".join(f"{a}->{2 * a}: {x:+.1%}" for a, x in zip(lags, chg)) +
           f"; B(32) = {s['B_median'][5]:.4f}, B(512) = {s['B_median'][-1]:.4f} ({s['B_median'][-1] / s['B_median'][5] - 1:+.1%}); "
           f"B(1) = {s['B_median'][0]:.4f}", None)


def test_F16():
    s = S2()
    A0, B0, Ae, _ = s["st"]["0"]
    wp, wm, ncl = FP.model_chain(A0, B0)
    Pm = FP.stationary_closed(wp, wm)
    Phi, Phe = FP.quasi_potential(A0, B0, Ae)
    P, E = s["P_fk1"], s["E_fk1"]
    sel = (P > 1e-6) & (E > 0)
    chi_k = np.sum((Pm[sel] - P[sel]) ** 2 / E[sel] ** 2) / sel.sum()
    chi_c = np.sum((Pm[sel] - P[sel]) ** 2 / (E[sel] ** 2 + (Pm[sel] * Phe[sel]) ** 2)) / sel.sum()
    report("F16", "sanity", "stationary state of the KM chain (A0, B0), micro, vs the KMC P_stat(d) of FK1, KMC seed-scatter errors",
           "chi^2/dof <= 3", f"{chi_k:.2f} ({int(sel.sum())} d values); with the quasi-potential error of the model too: {chi_c:.2f}",
           chi_k <= 3)
    S = S3()
    bs = FP.fk1_model_bootstrap(S["dt_c"])
    P8, E8 = s["r1"][0.275][0], s["r1"][0.275][1]
    sel8 = (P8 > 1e-6) & (E8 > 0)
    d = np.arange(-FP.N_FK, FP.N_FK + 1)
    mom = lambda p: (float(p @ np.abs(d)), float(np.sqrt(p @ d ** 2)))
    rows = []
    for v in FP.VARIANTS:
        P0, sd = bs[v]
        chi_r = np.sum((P0[sel8] - P8[sel8]) ** 2 / E8[sel8] ** 2) / sel8.sum()
        chi_b = np.sum((P0[sel8] - P8[sel8]) ** 2 / (E8[sel8] ** 2 + sd[sel8] ** 2)) / sel8.sum()
        selk = (P > 1e-6) & (E > 0)
        chi_kb = np.sum((P0[selk] - P[selk]) ** 2 / (E[selk] ** 2 + sd[selk] ** 2)) / selk.sum()
        rows.append(f"{v}: chi^2/dof vs R1 {chi_r:.2f} (R1 errors only) and {chi_b:.2f} (with the model bootstrap error; mean relative "
                    f"error of P {np.mean(sd[sel8] / P0[sel8]):.1%}); vs FK1 with the bootstrap {chi_kb:.2f}; <|d|> {mom(P0)[0]:.1f}, "
                    f"rms d {mom(P0)[1]:.1f}")
    report("F16", "report", f"decision 5: stationary state of each variant against the independent stage-8 R1 P(d) at beta = 0.275 "
           f"(5 seeds x 2e7), the model error from the KM bootstrap ({FP.N_BOOT} replicas of the FK1 seeds through estimate, filling "
           f"and closed form); R1: <|d|> {mom(P8)[0]:.1f}, rms d {mom(P8)[1]:.1f}", "both values (before / after the model error)",
           "; ".join(rows), None)


def flip_rows(variant):
    A0, B0 = state_AB(variant)
    wp, wm = FP.rates_scheme(A0, B0, FP.SCHEME[variant])
    ab = FP.banded_generator(wp, wm)
    return wp, wm, FP.flip_time(ab)


def test_F17():
    s = S2()
    lags = np.arange(0, 60001, 200)
    ds = [FP.series_d(r.path) for r in FP.fk1_runs()]
    Ck = FP.acf_kmc(ds, lags)
    tk, ik = FP.tau_from_acf(lags, Ck)
    N = FP.N_FK
    kms = {ms: FP.flip_time_kmc(ds, mstar=ms) for ms in (None, 50.0)}
    for v in FP.VARIANTS:
        wp, wm, t1 = flip_rows(v)
        Cm = FP.acf_model(wp, wm, lags)
        tm, im = FP.tau_from_acf(lags, Cm)
        rows = []
        for ms, (tau, err, nres, mstar) in kms.items():
            t_m = FP.mfpt(wp, wm, N + int(round(mstar)), N - int(round(mstar))) / 2
            rows.append(f"m* = {mstar:g}: KMC {tau:.0f} +- {err:.0f}, model MFPT/2 {t_m:.0f} (ratio {t_m / tau:.2f})")
        report("F17", "report", f"decision 2, variant {v}: flip time of d of the static chain (A0, B0) against KMC FK1 (a test, "
               "not a fit): model 1/|lambda_1|, exponential fit and integral of the autocorrelation C(t), residence MFPT",
               "ratio model/KMC (micro was 0.68 in step 2)",
               f"1/|lambda_1| {t1:.0f}; fit: KMC {tk:.0f}, model {tm:.0f} (ratio {tm / tk:.2f}); integral: KMC {ik:.0f}, model "
               f"{im:.0f} (ratio {im / ik:.2f}); " + "; ".join(rows) + f"; 1/|lambda_1| / KMC fit {t1 / tk:.2f}", None)


def test_F21():
    worst, rows = 0.0, []
    for v in FP.VARIANTS:
        for kind in ("C0", "C1"):
            for tau in (610.0, 2000.0):
                P = phases(kind, v, "0.1", tau)
                err = float(np.max(np.abs(np.roll(P, -50, axis=0) - P[:, ::-1])))
                worst = max(worst, err)
                rows.append(f"{v} {kind} tau {tau:g}: {err:.1e}")
    report("F21", "exact", "CP of the periodic state P(d, t + tau/2) = P(-d, t), both variants, C0 (dense expm) and C1 (CN + GMRES), "
           "dbeta = 0.1, tau = 610, 2000", "<= 1e-10", f"max {worst:.1e} (" + "; ".join(rows) + ")", worst <= 1e-10)


def test_F22():
    worst, rows = 0.0, []
    for v in FP.VARIANTS:
        arr = S3()["arrs"][(v, "0.1")]
        for tau in (610.0, 1000.0):
            P0, _ = FP.c0_phases(arr, tau)
            P1, _, _ = FP.c1_phases(arr, tau, P0[0], delayed=False)
            Pc, _, _ = FP.c0_phases_cn(arr, tau, P0[0])
            err = float(np.max(np.abs(P1 - Pc)))
            worst = max(worst, err)
            rows.append(f"{v} tau {tau:g}: {err:.1e} (C1 zero delays vs C0 on the same CN path); CN vs dense expm "
                        f"{float(np.max(np.abs(Pc - P0))):.1e}")
    report("F22", "exact", "C1 with all delays 0 = C0 built from dA_R' + dA_L' = dA_b (same CN + GMRES path), both variants, dbeta = 0.1",
           "<= 1e-10", f"max {worst:.1e} (" + "; ".join(rows) + ")", worst <= 1e-10)
    arr = S3()["arrs"][("micro", "0.1")]
    mS, vS = S3()["mS"], S3()["vS"]
    tau = 610.0
    P0, _ = FP.c0_phases(arr, tau)
    a, _, _ = FP.c1_phases(arr, tau, P0[0], dt_max=1.0)
    b, _, _ = FP.c1_phases(arr, tau, P0[0], dt_max=0.5)
    oa, ob = FP.observables(a, mS, vS), FP.observables(b, mS, vS)
    report("F22", "report", "C1 time-step convergence (the delays switch single d values inside a step): dt_max = 1 vs 0.5, micro, "
           "tau = 610", "difference of the spread", f"spread {oa['spread']:.4f} vs {ob['spread']:.4f} (relative {abs(oa['spread'] - ob['spread']) / ob['spread']:.1e}); "
           f"max |dP| {float(np.max(np.abs(a - b))):.1e}", None)


def test_F23():
    rows, ok = [], True
    for v in FP.VARIANTS:
        arr = S3()["arrs"][(v, "0.1")]
        w1 = FP.rates_scheme(arr["Ab"], arr["Bp"], arr["scheme"])
        w2 = FP.rates_scheme(-arr["Ab"][::-1], arr["Bp"][::-1], arr["scheme"])
        Pavg = FP.stationary_closed(0.5 * (w1[0] + w2[0]), 0.5 * (w1[1] + w2[1]))
        P, _ = FP.c0_phases(arr, 0.5)
        e0 = float(np.abs(P[0] - Pavg).sum())
        P, _ = FP.c0_phases(arr, 0.05)
        e00 = float(np.abs(P[0] - Pavg).sum())
        P, _ = FP.c0_phases(arr, 1.0e5)
        st1 = FP.stationary_closed(*w1)
        st2 = FP.stationary_closed(*w2)
        e1 = float(np.abs(P[50] - st1).sum())
        e2 = float(np.abs(P[0] - st2).sum())
        ok = ok and max(e00, e1, e2) <= 1e-3 and e00 < e0
        rows.append(f"{v}: tau 0.5 vs the averaged generator {e0:.1e}, tau 0.05 {e00:.1e} (O(tau)); tau 1e5: end of half 1 vs stationary state of its rates {e1:.1e}, "
                    f"end of half 2 {e2:.1e}")
    report("F23", "conv", "C0 limits: tau -> 0 the stationary state of the averaged generator (1/2)(Q1 + Q2); tau -> infinity the end of "
           "each half-period = the stationary state of that half's rates (L1 distance)", "<= 1e-3", "; ".join(rows), ok)
    S = S3()
    rows = []
    mS, vS = S["mS"], S["vS"]
    for v in FP.VARIANTS:
        arr = S["arrs"][(v, "0.1")]
        P, _ = FP.c0_phases(arr, 0.5)
        o = FP.observables(P, mS, vS)
        rows.append(f"{v}: C0 spread at tau = 0.5: {o['spread']:.1f}")
    kmc0 = FP.kmc_spread_area(0.1)
    report("F23", "report", "the tau -> 0 limit of the model against the static state of the KMC: the averaged drift (A_b(d) - A_b(-d))/2 "
           "is not A0 (the rate dependence of A is nonlinear) and B_b is 9-14 % below B0 (F36)", "KMC static (stage-8 R1): 51.9",
           "; ".join(rows) + f"; KMC tau = {kmc0['tau'][0]:g}: {kmc0['spread'][0]:.1f}", None)


def r1_moments():
    """<n_k>, Var n_k of the stage-8 R1 runs at beta = 0.275 (mean over the seeds), from p(n1, n2)."""
    outs = [FP.read_output_light(p) for p in FP.r1_paths(0.275)]
    n = np.arange(FP.N_FK + 1.0)
    res = []
    for o in outs:
        P, _ = FP.p_matrix(o)
        m1, m2 = P.sum(1) @ n, P.sum(0) @ n
        res.append((m1, m2, P.sum(1) @ n ** 2 - m1 ** 2, P.sum(0) @ n ** 2 - m2 ** 2))
    r = np.array(res)
    return r.mean(0), r.std(0, ddof=1) / math.sqrt(len(r))


def test_F24():
    S = S3()
    ref, err = r1_moments()
    rows, ok = [], True
    for v in FP.VARIANTS:
        A0, B0 = state_AB(v)
        wp, wm = FP.rates_scheme(A0, B0, FP.SCHEME[v])
        P = FP.stationary_closed(wp, wm)[None, :]
        o = FP.observables(P, S["mS"], S["vS"])
        mod = (o["m1"][0], o["m2"][0], o["V1"][0], o["V2"][0])
        rel = [abs(m / r - 1) for m, r in zip(mod, ref)]
        ok = ok and max(rel) <= 0.05
        rows.append(f"{v}: <n1>, <n2>, Var n1, Var n2 = " + ", ".join(f"{x:.2f}" for x in mod) + " (relative " + ", ".join(f"{x:.1%}" for x in rel) + ")")
    report("F24", "sanity", "static mapping A.4 at the stationary state of (A0, B0): <n_k>, Var n_k vs stage-8 R1 (beta = 0.275, 5 seeds): "
           + ", ".join(f"{x:.2f} +- {e:.2f}" for x, e in zip(ref, err)), "5 %", "; ".join(rows), ok)


def td_ref(db):
    k = FP.kmc_spread_area(db)
    return k


def letters_text(ext, ref_ext):
    ml, kl = FP.match_letters(ext), FP.match_letters(ref_ext)
    out = []
    for L in "ABCD":
        m, k = ml[L], kl[L]
        ms = "none" if m is None else f"{m[0]:.2f}/{m[1]:.1f}"
        ks = "none" if k is None else f"{k[0]:.2f}/{k[1]:.1f}"
        out.append(f"{L} {ms} (KMC {ks})")
    return ", ".join(out)


def spread_rows(code, model, db):
    S = S3()
    k = td_ref(db)
    ref_ext = FP.extrema_list(k["tN"], k["spread"], 3.0)
    big = k["tN"] >= 0.5
    for v in FP.VARIANTS:
        d = S["fc"][(v, str(db), model)]
        ext = FP.extrema_list(d["tau_over_N"], d["spread"], 1.0)
        mod = np.interp(k["tN"], d["tau_over_N"], d["spread"])
        rms = float(np.sqrt(np.mean((mod - k["spread"]) ** 2)))
        rms_n = float(np.sqrt(np.mean(((mod - k["spread"]) / k["spread_err"]) ** 2)))
        corr = float(np.corrcoef(mod[k["tN"] >= 0.3], k["spread"][k["tN"] >= 0.3])[0, 1])
        txt = (f"{model} {v}, dbeta {db}: rms spread difference {rms:.1f} particles over {len(k['tN'])} KMC taus "
               f"(chi-like {rms_n:.1f} sigma), correlation with KMC (tau/N >= 0.3) {corr:+.2f}; model range {d['spread'].min():.1f} ... "
               f"{d['spread'].max():.1f} (KMC {k['spread'].min():.1f} ... {k['spread'].max():.1f}); spread at tau = 0.5 (static limit): "
               f"{np.interp(0.5 / FP.N_FK, d['tau_over_N'], d['spread']):.1f} (KMC {k['spread'][0]:.1f}); at tau = 1e4: {d['spread'][-1]:.1f} "
               f"(KMC {k['spread'][-1]:.1f}); extrema (prominence >= 1): "
               + (", ".join(f"{e[2]} {e[0]:.2f}/{e[1]:.1f}" for e in ext[:10]) or "none") + (f" (+ {len(ext) - 10} more)" if len(ext) > 10 else ""))
        if db == 0.1:
            txt += "; letters tau/N, value: " + letters_text(ext, ref_ext)
        else:
            txt += "; KMC extrema: " + ", ".join(f"{e[2]} {e[0]:.2f}/{e[1]:.1f}" for e in ref_ext)
        report(code, "report", f"spread of the model vs KMC (TD4/TD8), {model} {v}, dbeta = {db}", "positions A-D and values / table", txt, None)


def test_F25():
    spread_rows("F25", "C0", 0.1)


def test_F26():
    spread_rows("F26", "C1", 0.1)


def area_rows(code, model, db):
    S = S3()
    k = td_ref(db)
    mtN, mA = FP.mf_area(db)
    on_k = FP.onset_rules(k["tN"], k["area"])
    on_m = FP.onset_rules(mtN, mA)
    for v in FP.VARIANTS:
        d = S["fc"][(v, str(db), model)]
        sel = (k["tN"] >= 25) & np.isfinite(k["area"])
        mod = np.interp(k["tN"][sel], d["tau_over_N"], d["area_over_N2"])
        rms = float(np.sqrt(np.mean((mod - k["area"][sel]) ** 2))) if sel.any() else float("nan")
        mf = np.interp(k["tN"][sel], mtN, mA)
        rms_mf = float(np.sqrt(np.mean((mf - k["area"][sel]) ** 2))) if sel.any() else float("nan")
        on = FP.onset_rules(d["tau_over_N"], d["area_over_N2"])
        i = int(np.nanargmax(d["area_over_N2"]))
        txt = (f"{model} {v}, dbeta {db}: rms of A/N^2 vs KMC on tau/N >= 25 ({int(sel.sum())} points): {rms:.4f} (mean field {rms_mf:.4f}); "
               f"A/N^2 maximum {d['area_over_N2'][i]:.4f} at tau/N = {d['tau_over_N'][i]:.2f} (KMC {np.nanmax(k['area']):.4f}, MF {mA.max():.4f}); "
               f"onset by the D29 rules (i) threshold 0.01, (ii) linear fit: model ({on[0]:.2f}, {on[1]:.2f}), KMC ({on_k[0]:.2f}, {on_k[1]:.2f}), "
               f"MF ({on_m[0]:.2f}, {on_m[1]:.2f})")
        report(code, "report", f"one-lobe area A/N^2 vs KMC (TD8) and mean field (stage-11 TM5), {model} {v}, dbeta = {db}",
               "rms on tau/N >= 25; onset by the D29 rules", txt, None)


def test_F27():
    for model in ("C0", "C1"):
        area_rows("F27", model, 0.1)


def test_F28():
    S = S3()
    kl, ml = FP.kmc_loops(), FP.mf_loops()
    lp = FP.read_loops()
    rows = []
    for tau in FP.LOOP_TAUS:
        if tau not in kl:
            continue
        k = kl[tau]
        parts = []
        for v in FP.VARIANTS:
            for model in ("C0", "C1"):
                m = lp[(v, model, tau)]
                dist = np.sqrt((m["n1"] - k["n1"]) ** 2 + (m["n2"] - k["n2"]) ** 2)
                parts.append(f"{model} {v} {np.sqrt(np.mean(dist ** 2)):.1f}")
        if tau in ml:
            mm = ml[tau]
            dist = np.sqrt((mm["mf_n1_sym"] - k["n1"]) ** 2 + (mm["mf_n2_sym"] - k["n2"]) ** 2)
            parts.append(f"MF {np.sqrt(np.mean(dist ** 2)):.1f}")
        rows.append(f"tau {tau:g} (KMC error {np.mean(np.hypot(k['n1_err'], k['n2_err'])):.1f}): " + ", ".join(parts))
    report("F28", "report", "loops <n1>(t_i), <n2>(t_i), dbeta = 0.1, rms distance (particles) over the 100 phase points to the KMC TD7 loop: "
           "C0 and C1, micro and coarse, and the stage-11 mean field (CP-symmetrised)", "rms per phase point", "; ".join(rows), None)


def test_F29():
    for model in ("C0", "C1"):
        spread_rows("F29", model, 0.05)
        area_rows("F29", model, 0.05)


def td3_var_d():
    """Stage-9 TD3 (in place): Var d at the four strobe phases t_j = j tau/4 of each tau, from the cell probabilities."""
    a = FP.rd_td(os.path.join(FP.SOURCES_TD, "TD3_strobe_p_N200.csv"))
    out = {}
    for tau in np.unique(a["tau"]):
        for j in range(4):
            m = (a["tau"] == tau) & (a["j"] == j)
            P = a["P"][m]
            d = a["n1"][m] - a["n2"][m]
            P = P / P.sum()
            out[(float(tau), j)] = float(P @ d ** 2 - (P @ d) ** 2)
    return out


def test_F30():
    ref = td3_var_d()
    rows = []
    for tau in sorted({k[0] for k in ref}):
        parts = []
        for v in FP.VARIANTS:
            for kind in ("C0", "C1"):
                P = phases(kind, v, "0.1", tau)
                vd = [float(P[25 * j] @ np.arange(-FP.N_FK, FP.N_FK + 1.0) ** 2 - (P[25 * j] @ np.arange(-FP.N_FK, FP.N_FK + 1.0)) ** 2) for j in range(4)]
                parts.append(f"{kind} {v} " + "/".join(f"{x:.0f}" for x in vd))
        rows.append(f"tau {tau:g}: KMC " + "/".join(f"{ref[(tau, j)]:.0f}" for j in range(4)) + "; " + ", ".join(parts))
    report("F30", "report", "Var d(t) at the four strobe phases t = 0, tau/4, tau/2, 3 tau/4 (stage-9 TD3 p(n1, n2), 5 taus, in place) "
           "against the models (dbeta = 0.1)", "Var d (particles^2)", "; ".join(rows), None)


_FG = {}


def FG():
    if not _FG:
        t0 = time.perf_counter()
        res, secs = FP.run_fg(S3())
        _FG["res"], _FG["secs"] = res, secs
    return _FG["res"]


def test_F31():
    rows, ok = [], True
    for r in FG():
        g, det = r["gillespie"], r["det"]
        z = (g["m1"] - det["m1"]) / g["m1_err"]
        zs = (g["spread"] - det["spread"]) / g["spread_err"]
        chi = float(np.mean(z ** 2))
        ok = ok and abs(zs) <= 3 and chi <= 2
        rows.append(f"tau {r['tau']:g}: spread {g['spread']:.3f} +- {g['spread_err']:.3f} vs {det['spread']:.3f} (z {zs:+.1f}); "
                    f"<n1>(t_i): chi^2/100 {chi:.2f}, max |z| {np.max(np.abs(z)):.1f}; {r['seconds_gillespie']:.0f} s")
    report("F31", "exact", "Gillespie of C0 (micro, dbeta = 0.1; 40000 independent walkers, one period from the periodic state, 20 groups) vs "
           "the deterministic solution: spread (within 3 sigma) and <n1>(t_i) (chi^2/dof <= 2 over the 100 phase points)",
           "within 3 sigma", "; ".join(rows), ok)


def test_F32():
    rows = []
    for r in FG():
        det = r["det"]
        parts = []
        for dt in (0.1, 0.05):
            l = r["langevin"][dt]
            parts.append(f"dt {dt}: spread {l['spread']:.3f} +- {l['spread_err']:.3f} (diff {l['spread'] - det['spread']:+.3f}), rms <n1>(t_i) diff "
                         f"{float(np.sqrt(np.mean((l['m1'] - det['m1']) ** 2))):.3f} (stat. {float(np.mean(l['m1_err'])):.3f})")
        rows.append(f"tau {r['tau']:g}: deterministic {det['spread']:.3f}; " + "; ".join(parts))
    report("F32", "report", "Langevin (Euler-Maruyama, A and B interpolated linearly, reflecting ends; 20000 walkers) vs C0 (micro, dbeta = 0.1): "
           "spread and <n1>(t_i) at dt = 0.1 and 0.05", "difference shrinking with dt (limited by the statistical error)", "; ".join(rows), None)



# =============================================================================
# E.8 bookkeeping
# =============================================================================

COPY_RE = re.compile(r'^# BEGIN COPY from "(8\) Two Species Large N/[^"]+)" v(\S+), function (\S+); do not edit here$')


def source_block(text, name):
    """Top-level def/class/assignment `name`, verbatim, up to the next top-level line, trailing
    blank lines dropped."""
    lines = text.split("\n")
    starts = (f"def {name}(", f"class {name}:", f"class {name}(", f"{name} = ")
    for k, s in enumerate(lines):
        if s.startswith(starts):
            out = [s]
            for t in lines[k + 1:]:
                if t[:1] not in ("", " ", "\t"):
                    break
                out.append(t)
            while out and out[-1] == "":
                out.pop()
            return "\n".join(out) + "\n"
    return None


def copied_blocks(path):
    with open(path, encoding="utf-8") as f:
        lines = f.read().split("\n")
    out, k = [], 0
    while k < len(lines):
        m = COPY_RE.match(lines[k])
        if m:
            j = lines.index("# END COPY", k)
            out.append((m.group(1), m.group(2), m.group(3), "\n".join(lines[k + 1:j]) + "\n"))
            k = j
        k += 1
    return out


def source_text(src):
    with open(os.path.join(FP.HERE, "..", src), encoding="utf-8") as f:
        text = f.read()
    return text, re.search(r'^VERSION = "([^"]+)"', text, re.M).group(1)


def test_F33():
    expected = {"fokkerplanck.py": 19, "fig_fokkerplanck.py": 5}
    for f, n_exp in expected.items():
        blocks = copied_blocks(os.path.join(HERE, f))
        bad = []
        for src, ver, name, text in blocks:
            s, v = source_text(src)
            if source_block(s, name) != text or v != ver:
                bad.append(name)
        report("F33", "exact", f"{f}: every BEGIN COPY ... END COPY block = the function in the file its marker names "
               f"(and the marker version = that file's VERSION)", f"{n_exp} of {n_exp} identical",
               f"{len(blocks) - len(bad)} of {len(blocks)} identical" + (f"; differing: {', '.join(bad)}" if bad else ""),
               len(blocks) == n_exp and not bad)
        srcs = sorted({b[0] for b in blocks})
        report("F33", "report", f"{f}: source files named by the markers", "", ", ".join(srcs), None)


STEP1 = ["F1", "F2", "F3", "F4", "F5", "F7", "F8", "F9", "F10", "F11", "F12", "F33"]
STEP2 = ["F6", "F13", "F14", "F15", "F16", "F17", "F18", "F19", "F20", "F36", "F37", "F38"]
STEP3 = ["F14b", "F21", "F22", "F23", "F24", "F25", "F26", "F27", "F28", "F29", "F30", "F31", "F32"]


def write_report(times, total):
    import scipy
    os.makedirs(FP.DATA, exist_ok=True)
    n = {v: sum(1 for r in ROWS if r[5] == v) for v in ("pass", "FAIL", "report")}
    with open(REPORT, "w", encoding="utf-8", newline="\n") as f:
        f.write("# Test report, stage 12 (Fokker-Planck), steps 1-3 of [FP] Part I\n\n")
        f.write(f"- program: test_fokkerplanck.py with fokkerplanck.py {FP.VERSION}\n")
        f.write(f"- date: {time.strftime('%Y-%m-%d %H:%M')}; Python {platform.python_version()}, NumPy {np.__version__}, "
                f"SciPy {scipy.__version__}; {platform.processor() or platform.machine()}, {os.cpu_count()} logical CPUs\n")
        f.write(f"- result: {n['pass']} pass, {n['FAIL']} FAIL, {n['report']} report; wall time {total:.1f} s\n")
        f.write("- run times (s): " + ", ".join(f"{k} {v:.1f}" for k, v in times.items()) + "\n\n")
        f.write("| test | kind | what | expected | measured | verdict |\n|---|---|---|---|---|---|\n")
        for r in ROWS:
            f.write("| " + " | ".join(str(c).replace("|", "/") for c in r) + " |\n")


def main(argv):
    full = "--step" in argv
    step = int(argv[argv.index("--step") + 1]) if full else 3
    names = [a for a in argv if re.match(r"F\d", a)] or (STEP1 + (STEP2 if step >= 2 else []) + (STEP3 if step >= 3 else []))
    t0 = time.perf_counter()
    times = {}
    for name in names:
        t = time.perf_counter()
        globals()[f"test_{name}"]()
        times[name] = time.perf_counter() - t
    total = time.perf_counter() - t0
    print(f"{sum(r[5] == 'pass' for r in ROWS)} pass, {sum(r[5] == 'FAIL' for r in ROWS)} FAIL, "
          f"{sum(r[5] == 'report' for r in ROWS)} report; {total:.1f} s")
    print("times: " + ", ".join(f"{k} {v:.1f}" for k, v in times.items()))
    if full:
        write_report(times, total)
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
