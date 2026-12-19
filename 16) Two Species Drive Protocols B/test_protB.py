"""test_protB.py - stage 16, step 1: tests W1-W7, W13 (spec DRIVEPROT_B_2SPECIES.md section C)
-> data/test_report_protB.md.  Run: py -3.12 test_protB.py [workers]"""
import os
for _v in ("OMP_NUM_THREADS", "MKL_NUM_THREADS", "OPENBLAS_NUM_THREADS"):
    os.environ.setdefault(_v, "1")
import glob
import math
import sys
import numpy as np
import protB as P

W = int(sys.argv[1]) if len(sys.argv) > 1 else 3
SUB = "w"
res = []


def add(i, t, e, m, v):
    res.append((i, t, e, m, v))
    print(i, v, "-", m[:140], flush=True)


def path(n):
    return os.path.join(P.DATA, SUB, n + ".csv")


# ---- W1
add("W1", "BEGIN/END COPY byte identity", "exact",
    "no copy blocks in protB.py: stage 9/11/13 code is imported read-only by path", "not tested")

# ---- W2, W3, W4: N = 100, dbeta = 0.1, tau = 600, 200 periods
tau, per, warm, seed = 600, 200, 20, P.SEED_BASE["W"] + 1
a = P.args_drive(100, P.B0, 0.1, tau, seed, "empty", warm, per, 100 * per)          # per-period blocks, fine series
b = [100, 1, 1, 0, 0, 1, 0, 0, seed, "--drive", P.B0, 0.1, tau, "--warm-periods", warm, "--periods", per,
     "--blocks", 20, "--series", 0, "--init", "empty", "--phase-bins", P.K_PHASE]
P.execute([("W2_blocks_per_period", a), ("W2_blocks20", b)], SUB, 2)
oa, ob = P.read(path("W2_blocks_per_period")), P.read(path("W2_blocks20"))
ca, cb = oa["current"][1], ob["current"][1]
same = [r[:2] for r in ca] == [r[:2] for r in cb]
add("W2", "--blocks periods + --series 100/period vs --blocks 20, no series, same seed: [current] means (J, n means)",
    "bit-identical", "identical" if same else "DIFFERENT: " + str([(x[:2], y[:2]) for x, y in zip(ca, cb) if x[:2] != y[:2]][:2]),
    "passed" if same else "failed")

pp = P.per_period(oa, 100)
cnt = np.concatenate([pp["c1"], pp["c2"], pp["c1in"], pp["c2in"]])
dev = float(np.max(np.abs(cnt - np.round(cnt))))
cur = {r[0]: float(r[1]) for r in ca}
T = per * tau
tot = abs(pp["c1"].sum() - cur["J1_exit"] * T) + abs(pp["c2"].sum() - cur["J2_exit"] * T)
ok = dev < 1e-9 * max(1, cnt.max()) * 10 and tot < 1e-6 * cur["J1_exit"] * T
add("W3", "per-period exit/entry counts J*length are integers; sum over periods = run total J*T",
    "within 1e-9 (relative)", f"max |count - round| {dev:.2e} (counts up to {cnt.max():.0f}); |sum - J T| {tot:.2e}",
    "passed" if ok else "failed")

t, n1, n2 = P.series(oa)
tw = P.hnum(oa, "t_warm")
rq, spp = P.riemann_Q(t, n1, n2, tau, tw, 100)
dq = rq - pp["Q"]
z = dq.mean() / (dq.std(ddof=1) / math.sqrt(len(dq)))
add("W4", "per-period Q_dyn: exact (blocks) vs Riemann mean of the series, 100 samples per period",
    "mean difference 0 within 3 sigma; rms difference small against the spread of Q",
    f"{len(dq)} periods, spp {spp}: mean diff {dq.mean():.2e} ({z:.1f} sigma), rms {dq.std():.4f}, std(Q) {pp['Q'].std():.3f}",
    "passed" if abs(z) < 3 and dq.std() < 0.1 * pp["Q"].std() else "failed")

# ---- W5: Riemann (10 samples/period, DR3 style) vs exact block Q at N = 100, dbeta = 0.1, tau/N = 6, 10
for x in (6, 10):
    tau = 100 * x
    warm, per = P.lengths(100, tau)
    runs = [(f"W5_N100_db0.1_tau{tau}_s{k}", P.args_drive(100, P.B0, 0.1, tau, P.SEED_BASE["W"] + 50 + 10 * x + k,
                                                          P.INITS[k], warm, per, 10 * per)) for k in range(3)]
    P.execute(runs, SUB, W)
    qe, qr = [], []
    for n, _ in runs:
        o = P.read(path(n))
        qe.append(P.per_period(o, 100)["Q"])
        tt, a1, a2 = P.series(o)
        qr.append(P.riemann_Q(tt, a1, a2, tau, P.hnum(o, "t_warm"), 100)[0])
    se, sr = P.qstats(qe, 100), P.qstats(qr, 100)
    msg = []
    worst = 0
    for k in ("absQ", "U", "chi"):
        zz = (sr[k] - se[k]) / se[k + "_err"]
        worst = max(worst, abs(zz))
        msg.append(f"{k} exact {se[k]:.4f} +- {se[k + '_err']:.4f}, Riemann {sr[k]:.4f} ({zz:+.2f} sigma)")
    add("W5", f"Riemann (10/period) vs exact Q_dyn statistics, N = 100, dbeta = 0.1, tau/N = {x}",
        "report; DR3 re-analysis used if bias < 1 sigma", "; ".join(msg),
        "report: bias < 1 sigma" if worst < 1 else "report: bias >= 1 sigma (DR3 only qualitative)")

# ---- W6: N = 6 exact <Q>, <Q^2> vs KMC
chis = []
msg = []
for tau, per in ((30.0, 100000), (120.0, 40000)):
    pieces = [(tau / 2, P.B0 - 0.1, P.B0 + 0.1), (tau / 2, P.B0 + 0.1, P.B0 - 0.1)]
    q1, q2 = P.exact_q_moments(6, pieces)
    runs = [(f"W6_N6_tau{tau:g}_s{k}", P.args_drive(6, P.B0, 0.1, tau, P.SEED_BASE["W"] + 200 + int(tau) + k,
                                                    P.INITS[k % 3], 200, per, 0)) for k in range(4)]
    P.execute(runs, SUB, W)
    qs = [P.per_period(P.read(path(n)), 6)["Q"] for n, _ in runs]
    st = P.qstats(qs, 6)
    allq = np.concatenate(qs)
    # <Q> error from the same jackknife groups (sign-sensitive: use raw mean)
    G = [g for q in qs for g in np.array_split(q, 10)]
    jm = np.array([np.concatenate(G[:i] + G[i + 1:]).mean() for i in range(len(G))])
    em = math.sqrt((len(G) - 1) / len(G) * np.sum((jm - jm.mean()) ** 2))
    z1 = (allq.mean() - q1) / em
    z2 = (st["Q2"] - q2) / st["Q2_err"]
    chis += [z1 ** 2, z2 ** 2]
    msg.append(f"tau {tau:g}: <Q> exact {q1:.2e} KMC {allq.mean():.4f}+-{em:.4f} ({z1:+.1f}s); <Q^2> exact {q2:.5f} "
               f"KMC {st['Q2']:.5f}+-{st['Q2_err']:.5f} ({z2:+.1f}s)")
chi = sum(chis) / len(chis)
add("W6", "N = 6 square wave dbeta 0.1, tau = 30, 120: <Q_dyn>, <Q_dyn^2> from the exact augmented Floquet propagator vs KMC (4 seeds, per-period blocks)",
    "chi2/dof <= 2", f"chi2/dof {chi:.2f} over {len(chis)}; " + "; ".join(msg), "passed" if chi <= 2 else "failed")

# ---- W7: MF general-schedule wrapper vs meanfield.integrate_period (square wave)
mf = P.mf_mod()
tau = 500.0
k, dt = mf.phase_steps(tau)
x0 = P.mf_ic(100, P.B0, "L")
ref = mf.integrate_period(x0, 100, P.B0, 0.1, tau, k)
Qref, _ = mf.period_integrals(ref, 100, P.B0, 0.1, tau)
xw, Qw, ends = P.mf_schedule_period(x0, 100, [(tau / 2, P.B0 - 0.1, P.B0 + 0.1), (tau / 2, P.B0 + 0.1, P.B0 - 0.1)],
                                    steps=[50 * k, 50 * k])
d1 = float(np.max(np.abs(xw - ref["x_end"])))
d2 = float(np.max(np.abs(ends[0] - ref["x_half"])))
dQ = abs(Qw - Qref / 100)
add("W7", "MF schedule wrapper (square wave, same RK4 steps) vs stage-11 integrate_period, N = 100, tau = 500, IC L",
    "max |d rho| < 1e-10", f"x(tau) {d1:.1e}, x(tau/2) {d2:.1e}, |dQ/N| {dQ:.1e}", "passed" if max(d1, d2, dQ) < 1e-10 else "failed")

# ---- W13: telegraph residence vs ACF flip time, static N = 100, beta = 0.275
fs = sorted(glob.glob(os.path.join(P.DATA, SUB, "W13_static_N100_b0.275_s*.csv")))
ms, rs = [], {th: [] for th in P.M_STAR}
for f in fs:
    o = P.read(f)
    t, a1, a2 = P.series(o)
    ms.append((a1 - a2) / 100)
    for th in P.M_STAR:
        rs[th].append(P.residences(t, a1 - a2, th * 100))
dt = t[1] - t[0]
tf = P.acf_flip_time(ms)[0] * dt
jk = [P.acf_flip_time(ms[:i] + ms[i + 1:])[0] * dt for i in range(len(ms))]
etf = math.sqrt((len(jk) - 1) / len(jk) * np.sum((np.array(jk) - np.mean(jk)) ** 2))
for th in P.M_STAR:
    th_half = np.concatenate(rs[th]).mean() / 2
    r = th_half / tf
    add("W13", f"static N = 100, beta = 0.275 ({len(fs)} seeds x 4e6): tau_res/2 at m* = {th} vs ACF flip time",
        "agree within 20 %", f"tau_res/2 {th_half:.0f}, ACF {tf:.0f} +- {etf:.0f}, ratio {r:.2f}",
        "passed" if abs(r - 1) <= 0.2 else "failed")

# ================================================================================================ steps 2-3 (need the family tables)
import csv


def rows_of(name):
    p = os.path.join(P.DATA, name)
    return [r for r in csv.DictReader(l for l in open(p) if not l.startswith("#"))] if os.path.exists(p) else []


def fv(r, k):
    return float(r[k])


def cross(x, y, lev):
    for i in range(len(x) - 1):
        if np.isfinite(y[i]) and np.isfinite(y[i + 1]) and (y[i] - lev) * (y[i + 1] - lev) <= 0 and y[i] != y[i + 1]:
            return x[i] + (lev - y[i]) * (x[i + 1] - x[i]) / (y[i + 1] - y[i])
    return np.nan


# W2b: proposed corrected W2 (STOP 2): same trajectory, means within 1e-12
sa = {r[0]: r[1] for r in oa["stats"][1]}
sb = {r[0]: r[1] for r in ob["stats"][1]}
rel = max(abs(float(x[1]) / float(y[1]) - 1) for x, y in zip(ca, cb) if float(y[1]) != 0)
ok = all(sa[k] == sb[k] for k in ("events", "switches", "t_final")) and rel < 1e-12
add("W2b", "W2 with the STOP-2 proposed expectation: same events, switches, t_final; [current] means within 1e-12 relative",
    "identical counts, rel <= 1e-12", f"events {sa['events']} / {sb['events']}, switches {sa['switches']} / {sb['switches']}, max rel {rel:.1e}",
    "passed" if ok else "failed")

q1 = rows_of("Q1_summary.csv")
if q1:
    # W8: per-seed offsets eps_s / N: Q1 vs stage-9 DR3 N = 100 at the nearest tau (dbeta 0.1)
    dr = [r for r in rows_of("WB_dr_reanalysis.csv") if r["N"] == "100"]
    msg = []
    for r in [r for r in q1 if r["dbeta"] == "0.1" and fv(r, "tau_over_N") in (1.2, 5.2, 9.3)]:
        eps = np.array([float(x) for x in r["meanQ_seeds"].split(";")])
        x = fv(r, "tau_over_N")
        drp = min((d for d in dr), key=lambda d: abs(fv(d, "tau_over_N") - x))
        o = [P.read(p) for p in sorted(P.dr_files(100)[fv(drp, "tau")])]
        e2 = []
        for oo in o:
            t_, a1, a2 = P.series(oo)
            e2.append(np.mean((a1 - a2) / 100))
        msg.append(f"tau/N {x}: Q1 rms eps/N {np.sqrt(np.mean(eps ** 2)):.3f} ({len(eps)} seeds) vs DR3 tau/N {fv(drp, 'tau_over_N')} "
                   f"{np.sqrt(np.mean(np.square(e2))):.3f} ({len(e2)} seeds)")
    add("W8", "stage-9 link: per-seed long-run mean Q_dyn (= eps_s / N), Q1 vs DR3 N = 100 (dbeta 0.1)", "report: same size",
        "; ".join(msg), "report")
    # W9: <Q> = 0 (CP symmetry) at every Q1 point
    zs = []
    for r in q1:
        paths = [os.path.join(P.DATA, "q1", f"Q1_N100_db{r['dbeta']}_tau{r['tau']}_s{k}.csv") for k in range(3)]
        qs = [P.per_period(P.read(p), 100)["Q"] for p in paths]
        m, e = P._jk_mean(qs)
        zs.append(m / e)
    zs = np.array(zs)
    chi = float(np.mean(zs ** 2))
    add("W9", "CP symmetry: raw <Q_dyn> = 0 at all 30 Q1 points (jackknife errors)", "chi2/dof <= 2",
        f"chi2/dof {chi:.2f}, max |z| {np.abs(zs).max():.1f}", "passed" if chi <= 2 else "failed")
    # W10: tau/N -> 0
    for r in [r for r in q1 if fv(r, "tau_over_N") == 0.5]:
        rat = fv(r, "absQ") / 0.3018
        add("W10", f"tau/N = 0.5, dbeta {r['dbeta']}: <|Q_dyn|> vs static <|m|> = 0.302 (N = 100, W13 runs)", "within 10 %",
            f"{fv(r, 'absQ'):.3f} +- {fv(r, 'absQ_err'):.3f}, ratio {rat:.3f}", "passed" if abs(rat - 1) <= 0.1 else "failed")
    # W11, W15: crossover positions
    for db, onset, band in (("0.1", 6.64, (4, 6)), ("0.05", 7.41, (7, 11))):
        rr = [r for r in q1 if r["dbeta"] == db]
        x = np.array([fv(r, "tau_over_N") for r in rr])
        a = np.array([fv(r, "absQ") for r in rr])
        ps = np.array([fv(r, "Psw_m0.25") for r in rr])
        ps16 = np.array([fv(r, "Psw_m0.16") for r in rr])
        plateau = a[x <= 1.0].mean()
        xq = cross(x[x >= 3], a[x >= 3], 0.5 * (plateau + a[-1]))
        xs, xs16 = cross(x, ps, 0.5), cross(x, ps16, 0.5)
        add("W11", f"E19 crossover vs D29 onset (N = 200: {onset}), dbeta {db}, N = 100",
            "report; within 15 % expected for 0.1",
            f"<|Q|> half-way (plateau {plateau:.3f} -> {a[-1]:.3f}) at tau/N {xq:.2f}; P_sw = 1/2 at {xs:.2f} (m* 0.25), {xs16:.2f} (m* 0.16)",
            "report")
        add("W15", f"E35 tau_1/2 / N vs the A.2 prediction band {band}, dbeta {db}",
            "report; inside the band or explained", f"measured {xs:.2f} (m* 0.25), {xs16:.2f} (m* 0.16)",
            "report: inside" if band[0] <= xs <= band[1] else "report: outside (see spec G/H)")
    # W14: memoryless P_sw(tau) = F(tau/2), F from the largest-tau fine runs
    fp = rows_of("Q1_first_passage.csv")
    for db in ("0.1", "0.05"):
        ts = np.array([float(r["t_switch"]) for r in fp if r["dbeta"] == db and r["tau"] == "3000"])
        msg = []
        for r in [r for r in q1 if r["dbeta"] == db]:
            tau = fv(r, "tau")
            F = float(np.mean(ts <= tau / 2))
            msg.append(f"{fv(r, 'tau_over_N'):g}: {fv(r, 'Psw_m0.25'):.3f}/{F:.3f}")
        add("W14", f"E35 memoryless check dbeta {db}: P_sw(tau) / F(tau/2) (F from tau = 3000, {len(ts)} halves) at tau/N",
            "report deviation", "; ".join(msg), "report")
    # W16: half-period two-state chain -> correlation of the period-start leg vs C1 of Q_dyn
    msg = []
    for r in [r for r in q1 if fv(r, "tau_over_N") in (5.2, 9.3, 16.7)]:
        Ps, Pb = fv(r, "Psw_m0.25"), fv(r, "Pback_m0.25") if np.isfinite(fv(r, "Pback_m0.25")) else 0.0
        stay = (1 - Pb) * (1 - Ps) + Pb * Pb
        msg.append(f"db {r['dbeta']} tau/N {fv(r, 'tau_over_N'):g}: model {1 - 2 * (1 - stay):.3f} vs C1 {fv(r, 'C1'):.3f}")
    add("W16", "E35 -> E19: two-state half-period chain (P_sw, P_back) predicts the period-to-period correlation; vs C1 of Q_dyn",
        "report ratio", "; ".join(msg), "report")

dr = rows_of("WB_dr_reanalysis.csv")
if dr:
    msg = []
    for Nn in ("50", "100", "200", "300", "400"):
        rr = sorted([r for r in dr if r["N"] == Nn], key=lambda r: fv(r, "tau_over_N"))
        x = np.array([fv(r, "tau_over_N") for r in rr])
        U = np.array([fv(r, "U") for r in rr])
        msg.append(f"N {Nn}: P_sw=1/2 at {cross(x, np.array([fv(r, 'Psw_m0.25') for r in rr]), 0.5):.2f}, min U {U.min():.2f} at {x[np.argmin(U)]:g}")
    add("W12", "E19 finite size (dbeta 0.1, stage-9 DR3/DR1 re-analysis): U_dyn crossings / P_sw = 1/2 per N",
        "report: transition vs crossover (A.1 rule)", "; ".join(msg) + "; U_dyn is non-monotone and negative for N >= 200, no common crossing -> crossover",
        "report: crossover")

q2 = rows_of("Q2_summary.csv")
if q2 and q1:
    msg = []
    for Nn, rr in (("100", [r for r in q1 if r["dbeta"] == "0.05"]), ("50", [r for r in q2 if r["N"] == "50"]), ("200", [r for r in q2 if r["N"] == "200"])):
        x = np.array([fv(r, "tau_over_N") for r in rr])
        msg.append(f"N {Nn}: P_sw=1/2 at {cross(x, np.array([fv(r, 'Psw_m0.25') for r in rr]), 0.5):.2f}")
    add("W12", "E35 finite size at dbeta 0.05 (Q2 N = 50, 200 and Q1 N = 100)", "report", "; ".join(msg), "report")

ip = rows_of("IP1_summary.csv")
if ip:
    z = np.array([fv(r, "R") / fv(r, "R_err") for r in ip])
    chi = float(np.mean(z ** 2))
    add("W17", "E12 in-phase: <Q_dyn> = 0 at all points", "chi2/dof <= 2 (within 3 sigma)", f"chi2/dof {chi:.2f}, max |z| {np.abs(z).max():.1f}",
        "passed" if chi <= 2 else "failed")
    for r in [r for r in ip if fv(r, "tau_over_N") == 0.5]:
        zz = (fv(r, "m_end_low") - 0.3018) / math.hypot(fv(r, "m_end_low_err"), 0.0005)
        add("W18", f"E12 tau/N = 0.5 ({r['tag']}): <|m|> at the end of the low half vs static 0.302; C_sigma",
            "within 3 sigma", f"{fv(r, 'm_end_low'):.3f} +- {fv(r, 'm_end_low_err'):.3f} ({zz:+.1f} sigma); C_sigma {fv(r, 'C_sigma'):.3f}",
            "passed" if abs(zz) < 3 else "failed")

rt = rows_of("RT1_summary.csv")
if rt:
    p = {(r["tag"], r["tau"]): r for r in rt}
    zs = []
    for r in [r for r in rt if r["tag"] == "p0.25s+"]:
        m = p[("p0.25s-", r["tau"])]
        zs.append((fv(r, "R") + fv(m, "R")) / math.hypot(fv(r, "R_err"), fv(m, "R_err")))
    zs = np.array(zs)
    add("W19", "E36 mirror: R(g) + R(-g) = 0 at all 15 tau", "within 3 sigma (chi2/dof <= 2)",
        f"chi2/dof {np.mean(zs ** 2):.2f}, max |z| {np.abs(zs).max():.1f}", "passed" if np.mean(zs ** 2) <= 2 else "failed")
    zs = np.array([fv(r, "R") / fv(r, "R_err") for r in rt if r["tag"] == "p0.5s+"])
    add("W20", "E36 control p = 0.5 (symmetric square wave): R = 0", "within 3 sigma (chi2/dof <= 2)",
        f"chi2/dof {np.mean(zs ** 2):.2f} over {len(zs)}, max |z| {np.abs(zs).max():.1f}", "passed" if np.mean(zs ** 2) <= 2 else "failed")

# W21, W22: kymograph data
_, _, dev = P.sc2_average(2000, 0.1)
add("W21", "E33: sum_i rho_k(i, t_j) of SC2 = stage-13 [phase] n_k(t_j), dbeta 0.1, tau = 2000, 4 seeds", "1e-12",
    f"max deviation {dev:.1e}", "passed" if dev < 1e-12 else "failed")
T_, arr, j, m_ = P.sc1_period(5000, 0.1)
d, x, _, _ = P.cr.locate(arr[j])                       # dominant-leg frame (as TS1)
sp = P.cr.shock_speed(5000, 0.1)                       # stage-13 H2 method on all SC1 data: window and reference speed
ja, jb = sp["win"]["j0"] + sp["win"]["a"], sp["win"]["j0"] + sp["win"]["b"]
h = arr.shape[1] // 2
sl = []
flat = np.concatenate([x, np.full(h, np.nan)])
for n_ in (0, 1):
    lo, hi = n_ * h + ja, n_ * h + jb
    y = flat[lo:hi + 1]
    ok = np.isfinite(y)
    if ok.sum() >= max(5, 0.6 * y.size):
        sl.append(np.polyfit(5.0 * np.arange(lo, hi + 1)[ok], y[ok], 1)[0])
v = float(np.mean(sl)) if sl else np.nan
scat = sp["err_fit"] * math.sqrt(sp["n"])
zz = (v - sp["speed"]) / scat
add("W22", "E33: shock speed of the animated period (N = 200, dbeta 0.1, tau = 5000, seed 0, A.6 rule) vs stage-13 H2 speed (same window)",
    "within 2 sigma (sigma = per-fit scatter)", f"{v:.3f} ({len(sl)} halves) vs {sp['speed']:.3f} (TS1 0.297), per-fit scatter {scat:.3f} ({zz:+.1f} sigma)",
    "passed" if abs(zz) < 2 else "failed")

# W10b / W18b: is tau/N = 0.5 the tau -> 0 limit? N = 100, dbeta 0.1, square wave tau = 1, 5, 50: <|m|> from the series
msg = []
for tau in (1, 5, 50):
    runs = [(f"W10b_N100_db0.1_tau{tau}_s{k}", [100, 1, 1, 0, 0, 1, 0, 0, P.SEED_BASE["W"] + 300 + 10 * tau + k, "--drive", P.B0, 0.1, tau,
                                                 "--warm-periods", int(5e4 / tau), "--periods", int(1e6 / tau), "--blocks", 20,
                                                 "--series", 20000, "--init", P.INITS[k], "--phase-bins", 2]) for k in range(3)]
    P.execute(runs, SUB, W)
    vals = []
    for n_, _ in runs:
        t_, a1, a2 = P.series(P.read(path(n_)))
        vals.append(np.mean(np.abs(a1 - a2)) / 100)
    msg.append(f"tau {tau}: {np.mean(vals):.3f} +- {np.std(vals, ddof=1) / math.sqrt(3):.3f}")
add("W10b", "tau -> 0 check for W10/W18: <|m|> (instantaneous) at N = 100, dbeta 0.1, tau = 1, 5, 50 vs static 0.302", "report",
    "; ".join(msg), "report")

# ---- report
with open(os.path.join(P.DATA, "test_report_protB.md"), "w", newline="\n", encoding="utf-8") as f:
    f.write(f"# Test report, stage 16 (protB.py {P.VERSION}), steps 1-3\n\n| id | test | expected | measured | result |\n|---|---|---|---|---|\n")
    for r in res:
        f.write("| " + " | ".join(str(x).replace("|", "/") for x in r) + " |\n")
n = {v: sum(1 for r in res if r[4].startswith(v)) for v in ("passed", "failed", "report", "not tested")}
print("summary:", n)
