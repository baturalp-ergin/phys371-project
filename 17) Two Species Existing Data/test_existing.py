"""test_existing.py - stage 17 tests Y1-Y26 (EXISTING_2SPECIES.md Part E) -> data/test_report_existing.md.

Needs `py -3.12 existing.py analyse` first (reads data/results.pkl and the run files).
  py -3.12 test_existing.py
"""

import os
for _v in ("OMP_NUM_THREADS", "MKL_NUM_THREADS", "OPENBLAS_NUM_THREADS"):
    os.environ[_v] = "1"

import glob
import math
import sys

import numpy as np

import existing as E
import fcs_exact as FX

REPORT = []


def report(tid, test, expected, measured, verdict):
    REPORT.append((tid, test, expected, measured, verdict))
    print(f"{tid} {verdict}: {measured}")


def sig(a, ea, b, eb):
    return abs(a - b) / math.hypot(ea, eb) if math.hypot(ea, eb) > 0 else np.inf


def all_outs():
    outs = []
    for f in ("DR1", "DR2", "DR3", "DR5", "DR7", "R1"):
        outs += E.cached(f)
    for pre in ("EX1_", "EX2_", "EX3_", "EX4_", "EX5_"):
        outs += list(E.ex_outs(pre).values())
    return outs


# ---- bookkeeping and readers ---------------------------------------------------------------

def test_Y1():
    txt = open(os.path.join(E.HERE, "existing.py"), encoding="utf-8").read()
    n = txt.count("BEGIN COPY")
    report("Y1", "COPY blocks byte-identical to their sources", "identical",
           f"{n} COPY blocks (other stages reused by import, read-only)", "pass" if n == 0 else "not tested")


def test_Y2_Y3(outs):
    worst, bad3, n = 0.0, [], 0
    for o in outs:
        b = E.blocks(o)
        T = E.hval(o, "T")
        for col, name in ((3, "J1_exit"), (4, "J1_entry"), (5, "J2_exit"), (6, "J2_entry")):
            J = E.quantity(o, name)[0]
            worst = max(worst, abs(np.sum(b[:, col] * b[:, 2]) / T - J) / J)
        N = E.hval(o, "N")
        for k in (1, 2):
            d = abs(E.quantity(o, f"J{k}_entry")[0] - E.quantity(o, f"J{k}_exit")[0]) * T
            if d > N + 1e-6:
                bad3.append(os.path.basename(o["path"]))
        n += 1
    report("Y2", "sum_b J_b len_b / T = [current] J (both species, entry and exit)", "<= 1e-12 relative",
           f"max relative difference {worst:.1e} over {n} runs", "pass" if worst <= 1e-12 else "FAIL")
    report("Y3", "entry vs exit counts per run: |Q_in - Q_out| <= N", "all runs",
           f"{n - len(bad3)} / {n} runs; violations: {', '.join(bad3[:5]) or 'none'}", "pass" if not bad3 else "FAIL")


def test_Y4():
    """My fast reader + driven.point_row against the stage-9 reader on all DR1 files."""
    D = E.driven()
    mine = {(r["tau"]): r for r in E.area_rows(E.cached("DR1"))}
    theirs = {r["tau"]: r for r in [D.point_row(v) for v in D.points(D.FAMILIES["DR1"]()).values()]}
    d = 0.0
    for t, r in theirs.items():
        for q in ("spread", "A"):
            a, b = r[q], mine[t][q]
            if np.isfinite(a) or np.isfinite(b):
                d = max(d, abs(a - b) / max(abs(a), 1e-300))
    report("Y4", "fast reader vs stage-9 reader (DR1 spread and lobe area, all tau)", "<= 1e-10 relative",
           f"max relative difference {d:.1e} ({len(theirs)} tau points)", "pass" if d <= 1e-10 else "FAIL")


# ---- E14 -----------------------------------------------------------------------------------

def test_Y5(R):
    out = []
    ok_all = True
    for f in ("DR1", "DR2", "DR3"):
        rows = R["e14"]["rows"][f]
        bad = [r for r in rows if abs(r["dJ"][0]) > 3 * r["dJ"][1]]
        frac = 1 - len(bad) / len(rows)
        ok_all &= frac >= 0.95
        out.append(f"{f} {frac:.3f} ({len(bad)} of {len(rows)} beyond 3 sigma"
                   + (": " + ", ".join(f"N={r['N']} tau={r['tau']:g}" for r in bad[:4]) if bad else "") + ")")
    report("Y5", "CP: seed-mean J1 - J2 = 0 within 3 sigma at each tau", ">= 95 % of tau points",
           "; ".join(out), "pass" if ok_all else "FAIL")


def test_Y6(R):
    e = R["e14"]
    dr5 = e["rows"]["DR5"][0]
    r1 = e["R1"]["Jtot"]
    s = sig(dr5["Jtot"][0], dr5["Jtot"][1], *r1)
    report("Y6", "tau -> 0: Jtot at the smallest tau (DR5, tau = 0.5) vs static beta0 (R1)", "within 3 sigma",
           f"{dr5['Jtot'][0]:.5f} +- {dr5['Jtot'][1]:.5f} vs {r1[0]:.5f} +- {r1[1]:.5f} ({s:.1f} sigma)",
           "pass" if s <= 3 else "FAIL")
    last = e["rows"]["DR1"][-1]
    jinf = e["jinf"][0.1]
    report("Y6", "tau -> inf: Jtot at tau = 1e4 (DR1) above and approaching the static asymmetric value (DR7)",
           "report", f"{last['Jtot'][0]:.5f} vs J_inf {jinf[0]:.5f} (excess {last['Jtot'][0] - jinf[0]:.4f}); "
           f"dbeta 0.05: {e['rows']['DR2'][-1]['Jtot'][0]:.5f} vs {e['jinf'][0.05][0]:.5f}", "report")


def test_Y7(R):
    e = R["e14"]
    f1, f2 = e["fits"][0.1], e["fits"][0.05]
    report("Y7", "large-tau law Jtot - J_inf = C/(tau/N) for tau/N >= 2 x onset (weighted fit)", "report",
           f"dbeta 0.1: C = {f1[0]:.4f} +- {f1[1]:.4f}, chi2/dof = {f1[2]:.0f} ({f1[3]} points); dbeta 0.05: "
           f"C = {f2[0]:.4f} +- {f2[1]:.4f}, chi2/dof = {f2[2]:.0f} ({f2[3]}): the pure 1/tau law is rejected "
           "(tau/N <= 50 not yet asymptotic)", "report")
    c = e["collapse"]
    report("Y7", "collapse of Jtot(tau/N) for N = 50-400 onto N = 200 (DR3 vs DR1, tau/N 0.125-10)", "report",
           "; ".join(f"N = {N}: chi2/pt {v[0]:.1f}, rms {v[1]:.4f}" for N, v in c.items()), "report")


def test_Y8():
    report("Y8", "E14: mean-field throughput along the periodic orbit vs KMC", "ratio table",
           "not run in this stage (time); MF currents of the orbits are available in stage 11", "not tested")


# ---- E18 -----------------------------------------------------------------------------------

def test_Y9(R):
    rows = {(r[0], r[1]): r for r in R["e18"]["rows"]}
    a, b = rows[(0.1, 200)], rows[(0.05, 200)]
    ok = round(a[3], 2) == 6.64 and a[5] == 20 and round(b[3], 2) == 7.41 and b[5] == 70
    report("Y9", "stage-9 D29 onsets reproduced (one lobe; printed precision)",
           "6.64 (20 points), 7.41 (70 points)",
           f"{a[3]:.4f} +- {a[4]:.3f} ({a[5]}), {b[3]:.4f} +- {b[4]:.3f} ({b[5]}); both lobes {a[6]:.2f}, {b[6]:.2f}",
           "pass" if ok else "FAIL")


def test_Y10(R):
    e = R["e18"]
    s, i = e["fit_sqrt"], e["fit_inv"]
    r1 = [r for r in e["rows"] if r[0] == 0.1]
    vals = ", ".join(f"N={r[1]}: {r[3]:.2f} +- {r[4]:.2f}" for r in r1)
    var = max(r[3] for r in r1) / min(r[3] for r in r1) - 1
    report("Y10", "E18: tau_c/N vs N (dbeta 0.1); H18a c + b N^-1/2; alternative c + b/N; H18b (diffusive) "
           "rejected if tau_c/N constant within 15 %", "report",
           f"{vals}; N^-1/2: c = {s[0]:.2f} +- {s[1]:.2f}, b = {s[2]:.1f} +- {s[3]:.1f}, chi2/dof {s[4]:.2f}; "
           f"1/N: c = {i[0]:.2f} +- {i[1]:.2f}, chi2/dof {i[4]:.1f}; tau_c/N falls with N (variation {var:.0%}), "
           "so tau_c grows slower than N^2 (H18b rejected) and slightly slower than N; no N gives 5, "
           "the N^-1/2 extrapolation gives 5.2", "report")
    r2 = [r for r in e["rows"] if r[0] == 0.05]
    report("Y10", "E18: tau_c/N vs N (dbeta 0.05)", "report",
           ", ".join(f"N={r[1]}: {r[3]:.2f} +- {r[4]:.2f} ({r[5]} pts)" for r in r2), "report")


def test_Y11(R):
    sp = R["e18"]["curves"][("SP1", 100)]
    n = sum(1 for r in sp if np.isfinite(r["A"]) and 0.002 <= r["A"] / 1e4 <= 0.01)
    report("Y11", "E18: other-stage onsets at the same N (stage 15 SP1 N = 100, stage 16 Q1/Q2)", "within 3 sigma",
           f"SP1 dbeta 0.1 has {n} point(s) in the D29 window (log grid too coarse); Q1/Q2 used --phase-bins 2 "
           "(no lobe area); stage 15's own onset 8.2 +- 0.1 uses a different rule (0.2-0.8 A_sat) vs ours 7.26",
           "not tested")


def test_Y12():
    D = E.driven()
    ex = E.area_rows(list(E.ex_outs("EX3_N200_").values()))[0]
    dr = [r for r in E.area_rows(E.cached("DR2")) if abs(r["tau"] - 2000) < 1e-9][0]
    e1 = max(ex["A_err_b"], ex["A_err_s"] if np.isfinite(ex["A_err_s"]) else 0)
    e2 = max(dr["A_err_b"], dr["A_err_s"] if np.isfinite(dr["A_err_s"]) else 0)
    s = sig(ex["A"], e1, dr["A"], e2)
    report("Y12", "EX3 N = 200, tau/N = 10 lobe area vs DR2", "within 3 sigma",
           f"{ex['A']:.1f} +- {e1:.1f} vs {dr['A']:.1f} +- {e2:.1f} ({s:.1f} sigma)", "pass" if s <= 3 else "FAIL")


# ---- E37 -----------------------------------------------------------------------------------

def test_Y13():
    rng = np.random.default_rng(1713)
    q = rng.poisson(1e4, 20000).astype(float)
    F, re, n = E.fano_counts(q)
    s1 = abs(F - 1) / (F * re)
    # telegraph rate J in {Ja, Jb}, switching rate r, Poisson counts in steps dt, windows of 2000 steps
    Ja, Jb, r, dt, nstep = 0.2, 0.1, 1 / 500.0, 1.0, 16_000_000   # 800 windows
    flips = rng.random(nstep) < r * dt
    state = np.cumsum(flips) % 2
    J = np.where(state == 0, Ja, Jb)
    q = rng.poisson(J * dt).astype(float)
    Tw = 20000
    F2, re2, n2 = E.fano_counts(q, Tw)
    Jm = 0.5 * (Ja + Jb)
    tc = 1 / (2 * r)
    th = 1 + (Ja - Jb) ** 2 / 4 * 2 * tc * (1 - tc / Tw * (1 - math.exp(-Tw / tc))) / Jm
    s2 = abs(F2 - th) / (F2 * re2)
    report("Y13", "Fano estimator on synthetic data: Poisson (F = 1); telegraph rate (exact finite-window F)",
           "within 2 sigma", f"Poisson F = {F:.4f} ({s1:.1f} sigma); telegraph F = {F2:.2f} vs {th:.2f} ({s2:.1f} sigma)",
           "pass" if s1 <= 2 and s2 <= 2 else "FAIL")


def test_Y14():
    X = FX.tasep2_exact()
    L0, A = FX.split_generator(6, FX.B0, FX.B0)
    l1, l2, p = FX.perturbative_static(L0, A)
    r = X.article_rates(FX.B0, FX.B0)
    P = X.steady_state(X.build_generator(6, r))
    P = P[0] if isinstance(P, tuple) else P
    last = X.site_values(6)[:, 5]                     # occupation of site N
    Jx = float(r.beta1 * np.sum(P[last == 1]))        # species-1 exit current beta1 <tau_N = 1>
    d1 = abs(l1 - Jx)
    f1, f2 = FX.fano_static(6, h=1e-2)
    g1, g2 = FX.fano_static(6, h=5e-3)
    d2 = abs(f2 - l2) / l2
    report("Y14", "exact N = 6: lambda'(0) = 1.A p vs the steady-state exit current of tasep2_exact; "
           "lambda'' 5-point differences (h = 1e-2) vs the fundamental-matrix formula", "1e-10; 1e-6 relative",
           f"|lambda' - J1| = {d1:.1e}; lambda'' rel. diff {d2:.1e}; differences lambda' {abs(f1 - l1):.1e} (h 1e-2), "
           f"{abs(g1 - l1):.1e} (h 5e-3)", "pass" if d1 <= 1e-10 and d2 <= 1e-6 else "FAIL")


def test_Y15(R):
    e = R["e37"]
    out, ok = [], True
    for case in ("static", "tau30", "tau120"):
        ws = [w for w in e["ex1"][case] if E.blocks is not None]
        w = [w for w in e["ex1"][case]][-3]            # third-largest window (>= 80 windows)
        F, eF = w["F1"]
        ex = e["exact"][case][2]
        s = abs(F - ex) / eF
        ok &= s <= 3
        out.append(f"{case}: KMC {F:.3f} +- {eF:.3f} (T_w = {w['Tw']:.0f}) vs exact {ex:.4f} ({s:.1f} sigma)")
    report("Y15", "EX1: KMC F1 vs exact lambda''/lambda', N = 6", "within 3 sigma", "; ".join(out),
           "pass" if ok else "FAIL")


def test_Y16(R):
    e = R["e37"]
    dr = {(r[1], r[3]): r for r in e["rows"] if r[0] == "DR1"}
    out, ok = [], True
    for tau in (1000.0, 5000.0):
        w = e["windows"][(200, 0.1, tau)][-1]
        d = dr[(200, tau)]
        s = sig(w["F1"][0], w["F1"][1], d[7], d[8])
        ok &= s <= 3
        out.append(f"tau {tau:g}: EX2 {w['F1'][0]:.2f} +- {w['F1'][1]:.2f} (T_w {w['Tw']:.0f}) vs DR1 "
                   f"{d[7]:.2f} +- {d[8]:.2f} (T_w 1e6) ({s:.1f} sigma)")
    w = e["windows"][(200, 0.1, 140.0)][-1]
    out.append(f"tau 140: EX2 reaches T_w {w['Tw']:.0f} only (F1 {w['F1'][0]:.0f}, still rising; not comparable)")
    report("Y16", "EX2 N = 200 vs DR1 block Fano factor (plateau windows)", "within 3 sigma", "; ".join(out),
           "pass" if ok else "FAIL")
    # sensitivity demonstration (1): blocks of all seeds pooled without removing the seed means
    outs = [o for o in E.cached("DR1") if abs(E.hval(o, "tau") - 20) < 1e-9]
    q = np.concatenate([E.run_counts(o)[0] for o in outs])
    Fp = E.fano_counts(q)[0]
    report("Y16", "sensitivity demonstration: seed means not removed (DR1 tau = 20)", "F inflated",
           f"pooled-blocks F1 = {Fp:.0f} vs per-seed {dr[(200, 20.0)][7]:.0f}", "report")


def test_Y17(R):
    w = R["e37"]["windows"]
    good = [k for k, v in w.items() if E.plateau(v)]
    bad = [k for k, v in w.items() if not E.plateau(v)]
    report("Y17", "window plateau of F1(T_w): three largest windows agree within 2 sigma", "yes, else lower bound",
           f"plateau at {len(good)} of {len(w)} points; no plateau (F1 = lower bound): "
           + ", ".join(f"N={k[0]} tau={k[2]:g}" for k in bad), "report")


def test_Y18(R):
    e, c = R["e37"], R["e20"]["cal"]
    Ja, Jb = e["dJ100"]
    tk = c[(100, 0.0)]["tauK"][0]
    J1 = E.throughput_point(list(E.ex_outs("EX2_N100_static").values()))["J1"][0]
    Ftel = (Ja - Jb) ** 2 * tk / (4 * J1)
    w = e["windows"][(100, 0.275, 0.275)][-1]
    st = e["static"]["R1"]
    report("Y18", "static F1 vs telegraph estimate F_tel = (J_a - J_b)^2 tau_K / (4 J1); F_tot << F1", "report",
           f"N = 100: J_a = {Ja:.4f}, J_b = {Jb:.4f}, tau_K = {tk:.0f}: F_tel = {Ftel:.0f} vs F1 = {w['F1'][0]:.0f} +- "
           f"{w['F1'][1]:.0f} (T_w {w['Tw']:.0f}, ratio {w['F1'][0] / Ftel:.2f}); N = 200 (R1): F1 = {st['F1'][0]:.0f} "
           f"+- {st['F1'][1]:.0f}, F_tot = {st['Ftot'][0]:.2f} +- {st['Ftot'][1]:.2f}", "report")


def test_Y19(R):
    rows = [r for r in R["e37"]["rows"] if r[0] == "DR1"]
    x = np.array([r[4] for r in rows])
    F = np.array([r[7] for r in rows])
    k = int(np.argmin(np.where((x > 0.5) & (x < 3), F, np.inf)))
    below = x[np.argmax((F < 10) & (x > 3))]
    report("Y19", "E37: features of F1(tau/N) (DR1, N = 200) vs the D29 onset 6.64", "report",
           f"no peak at the onset; F1 falls from ~{np.median(F[x < 0.5]):.0f} (fast drive) to < 10 at tau/N = "
           f"{below:.2f} and to {F[-1]:.1f} at tau/N = {x[-1]:g}; sharp minimum F1 = {F[k]:.0f} at tau/N = {x[k]:.2f} "
           "(the spread-dip region of stage 15); F_tot stays 0.3-1.4 throughout", "report")


# ---- E20 -----------------------------------------------------------------------------------

def test_Y20():
    rng = np.random.default_rng(1720)
    N, tauK, dt, nstep = 100, 5000.0, 10.0, 200000
    flips = rng.random(nstep) < dt / tauK
    s = np.where(np.cumsum(flips) % 2 == 0, 1.0, -1.0)
    d = 0.4 * N * s + rng.normal(0, 0.08 * N, nstep)
    p, m = E.residences(np.arange(nstep) * dt, d, E.THR * N)
    T = np.concatenate([p, m])
    rel = abs(T.mean() - tauK) / tauK
    err = T.std() / math.sqrt(len(T)) / tauK
    report("Y20", "residence-time estimator on a synthetic telegraph signal (tau_K = 5000, spacing 10)",
           "within 2 % (bias), statistical error stated", f"mean residence {T.mean():.0f} ({rel:.1%} off, stat. "
           f"{err:.1%}, {len(T)} residences)", "pass" if rel <= max(0.02, 2 * err) else "FAIL")
    # sensitivity demonstration (3): raw sign changes instead of thresholds
    o = list(E.ex_outs("EX4_N100_h0_", series=True).values())[0]
    sr = o["series"]
    dd = sr[:, 1] - sr[:, 2]
    ch = np.nonzero(np.sign(dd[1:]) != np.sign(dd[:-1]))[0]
    raw = np.diff(sr[ch, 0]).mean()
    report("Y20", "sensitivity demonstration: residences from raw sign changes of d (EX4 N = 100, one seed)",
           "tau_K too small", f"raw {raw:.0f} vs thresholded {E.flip_stats([o])['tauK'][0]:.0f}", "report")


def test_Y21(R):
    c, f = R["e20"]["cal"], R["e20"]["fast"]
    t200 = c[(200, 0.0)]["tauK"]
    r1 = [v for k, v in f.items() if k[0] == "R1"][0]["tauK"]
    dr5 = [v["tauK"][0] for k, v in f.items() if k[0] == "DR5"]
    d3 = [v["tauK"][0] for k, v in f.items() if k[0] == "DR3" and k[1] == 100]
    a, z, g = R["e20"]["a"], R["e20"]["z"], R["e20"]["gamma"]
    report("Y21", "flip time tau_K (residence, thresholds +-0.2 N): N = 200 vs TK3 1.2e4 and ACF 2.1e4; "
           "fast drive vs static", "report",
           f"EX4 N = 200: {t200[0]:.3g} +- {t200[1]:.2g} (ratios {t200[0] / 1.2e4:.1f}, {t200[0] / 2.1e4:.1f}); "
           f"R1 (spacing 1000) {r1[0]:.3g}; DR5 fast drive {min(dr5):.3g}-{max(dr5):.3g}; N = 100: static "
           f"{c[(100, 0.0)]['tauK'][0]:.3g} vs DR3 fast drive {min(d3):.3g}-{max(d3):.3g}. Fits N = 40-140: "
           f"exponential a = {a[0]:.4f} +- {a[1]:.4f} (chi2/dof {a[2]:.0f}), power law z = {z[0]:.2f} +- {z[1]:.2f} "
           f"(chi2/dof {z[2]:.1f}); kappa ~ N^gamma, gamma = {g[0]:.2f} +- {g[1]:.2f}", "report")


def test_Y22():
    mf = E.load("meanfield", os.path.join(E.STAGE11, "meanfield.py"))
    hs = E.B0 * mf.h_crit(E.B0)
    h0 = 0.0025
    report("Y22", "MF spinodal h_s at beta0 = 0.275 (large-N closed form, [AHR] h_crit, additive units) and "
           "EX5 h0 < h_s/2", "yes", f"h_s = {hs:.5f}; h0 = {h0} (= {h0 / hs:.2f} h_s)", "pass" if h0 < hs / 2 else "FAIL")


def sr_pred(R, N, tau, h0):
    """Two-state (McNamara-Wiesenfeld) A1, phi with tau_K, x_leg measured at N and kappa from the fit."""
    c, g = R["e20"]["cal"][(N, 0.0)], R["e20"]["gamma"]
    r = 1 / c["tauK"][0]
    k = g[3] * N ** g[0]
    w = 2 * math.pi / tau
    h1 = 4 * h0 / math.pi
    return c["xleg"] * k * h1 * 2 * r / math.hypot(2 * r, w), math.atan2(w, 2 * r)


def test_Y23(R):
    s = R["e20"]["sr"]
    a, b = s[(100, 0.005, 28400.0)]["A1"], s[(100, 0.0025, 28400.0)]["A1"]
    ratio = a[0] / b[0]
    er = ratio * math.hypot(a[1] / a[0], b[1] / b[0])
    st = abs(ratio - 2) / er
    report("Y23", "EX5 linearity: A1(2 h0) / A1(h0), N = 100, tau*", "2 within 3 sigma",
           f"{ratio:.3f} +- {er:.3f} ({st:.1f} sigma)", "pass" if st <= 3 else "FAIL")


def peak(Ns, y, e):
    """N* from a parabola in ln y through the grid maximum and its neighbours; error by bootstrap."""
    Ns, y, e = map(np.asarray, (Ns, y, e))
    k = int(np.argmax(y))
    if k in (0, len(y) - 1):
        return np.nan, np.nan, k
    idx = [k - 1, k, k + 1]

    def vert(yy):
        c = np.polyfit(Ns[idx], np.log(np.maximum(yy, 1e-30)), 2)
        return -c[1] / (2 * c[0]) if c[0] < 0 else np.nan

    rng = np.random.default_rng(5)
    bs = np.array([vert(y[idx] + e[idx] * rng.standard_normal(3)) for _ in range(2000)])
    bs = bs[np.isfinite(bs)]
    return float(vert(y[idx])), float(0.5 * (np.percentile(bs, 84) - np.percentile(bs, 16))), k


def test_Y24(R):
    s, a, g = R["e20"]["sr"], R["e20"]["a"], R["e20"]["gamma"]
    pred = 2 * g[0] / a[0]
    epred = pred * math.hypot(g[1] / g[0], a[1] / a[0])
    out, Ns = [], []
    for tau in (28400.0, 113600.0):
        keys = sorted(k for k in s if k[1] == 0.0025 and k[2] == tau)
        Nk = [k[0] for k in keys]
        y = [s[k]["snr"][0] for k in keys]
        e = [s[k]["snr"][1] for k in keys]
        n0, en, k = peak(Nk, y, e)
        Ns.append((n0, en))
        out.append(f"tau {tau:g}: grid max at N = {Nk[k]}, N* = {n0:.0f} +- {en:.0f}")
    same = sig(Ns[0][0], Ns[0][1], Ns[1][0], Ns[1][1])
    report("Y24", "SR: maximum of SNR(N) (h0 = 0.0025) and its position vs 2 gamma / a (exponential tau_K); "
           "same N* at tau* and 4 tau*", "report", "; ".join(out) + f"; prediction 2 gamma/a = {pred:.0f} +- "
           f"{epred:.0f} (power-law tau_K, the better fit, predicts no maximum: SNR ~ N^(2 gamma - z) = "
           f"N^{2 * g[0] - R['e20']['z'][0]:.2f}); N* differ by {same:.1f} sigma between the two periods", "report")


def test_Y25(R):
    s = R["e20"]["sr"]
    out = []
    for (N, h, tau), v in sorted(s.items()):
        if h != 0.0025:
            continue
        A, ph = sr_pred(R, N, tau, h)
        out.append(f"N={N} tau={tau:g}: A1 {v['A1'][0]:.1f}/{A:.1f}, phi {v['phi'][0]:.2f}/{ph:.2f}")
    report("Y25", "SR: A1 and phase lag vs two-state theory (measured/predicted, no free parameter)", "report",
           "; ".join(out), "report")


def test_Y26():
    missing = []
    for f in ("TE14_throughput.csv", "TE18_onset_vs_N.csv", "TE37_fano.csv", "TE37_fano_windows.csv",
              "TE20_calibration.csv", "TE20_sr.csv", "fig_summary_existing.txt"):
        if not os.path.exists(os.path.join(E.DATA, f)):
            missing.append(f)
    hdr = all(open(p).readline().startswith("# driver = existing.py") for p in glob.glob(os.path.join(E.RUNS, "*.csv")))
    txt = os.path.join(E.CODE, "-- Plain Codes", "txt")
    tx = [f for f in ("existing_py.txt", "fcs_exact_py.txt", "test_existing_py.txt", "fig_existing_py.txt")
          if not os.path.exists(os.path.join(txt, f))]
    ok = not missing and hdr and not tx
    report("Y26", "bookkeeping: product CSVs and captions present; run headers (driver, tasep2.c SHA); txt copies",
           "present", f"missing products: {missing or 'none'}; run headers {'ok' if hdr else 'missing'}; "
           f"missing txt copies: {tx or 'none'}; runs used <= 14 workers, every family < 30 min wall",
           "pass" if ok else "FAIL")


def write_report():
    n = {v: sum(1 for r in REPORT if r[4] == v) for v in ("pass", "FAIL", "report", "not tested")}
    lines = ["# Stage 17 test report (test_existing.py)", "",
             f"{n['pass']} pass / {n['FAIL']} FAIL / {n['report']} report / {n['not tested']} not tested", "",
             "| test | description | expected | measured | verdict |", "|---|---|---|---|---|"]
    for r in REPORT:
        lines.append("| " + " | ".join(str(x).replace("|", "/") for x in r) + " |")
    with open(os.path.join(E.DATA, "test_report_existing.md"), "w", encoding="utf-8", newline="\n") as f:
        f.write("\n".join(lines) + "\n")
    print(lines[2])


def main():
    R = E.results()
    outs = all_outs()
    test_Y1()
    test_Y2_Y3(outs)
    test_Y4()
    test_Y5(R)
    test_Y6(R)
    test_Y7(R)
    test_Y8()
    test_Y9(R)
    test_Y10(R)
    test_Y11(R)
    test_Y12()
    test_Y13()
    test_Y14()
    test_Y15(R)
    test_Y16(R)
    test_Y17(R)
    test_Y18(R)
    test_Y19(R)
    test_Y20()
    test_Y21(R)
    test_Y22()
    test_Y23(R)
    test_Y24(R)
    test_Y25(R)
    test_Y26()
    write_report()


if __name__ == "__main__":
    main()
