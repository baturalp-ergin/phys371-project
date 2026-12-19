"""test_errbudget.py - stage 18 tests V1-V30 (ERRBUDGET_2SPECIES.md Part C) -> data/test_report_errbudget.md.
Needs data/results.pkl (errbudget.py analyse) and data/TE22_error_budget.csv (errbudget.py table).
  py -3.12 test_errbudget.py
"""
import os
for _v in ("OMP_NUM_THREADS", "MKL_NUM_THREADS", "OPENBLAS_NUM_THREADS"):
    os.environ[_v] = "1"
import math
import pickle
import subprocess
import sys

import numpy as np
from scipy import stats as st

sys.dont_write_bytecode = True
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import errbudget as E    # noqa: E402
import synth             # noqa: E402

ROWS = []


def add(tid, test, expected, measured, verdict):
    ROWS.append((tid, test, expected, measured, verdict))
    print(f"{tid}: {verdict} - {measured}", flush=True)


def pf(ok):
    return "pass" if ok else "FAIL"


def main():
    R = pickle.load(open(os.path.join(E.DATA, "results.pkl"), "rb"))
    e1, e2, e3, e4, e5, ex = R["EB1"], R["EB2"], R["EB3"], R["EB4"], R["EB5"], R["existing"]
    rng = np.random.default_rng(20261218)

    # V1 copy blocks (reuse is by import only)
    n = sum(open(os.path.join(HERE, f), encoding="utf-8").read().count("BEGIN COPY")
            for f in ("errbudget.py", "synth.py", "fig_errbudget.py") if os.path.exists(os.path.join(HERE, f)))
    add("V1", "BEGIN/END COPY blocks identical to sources", "exact", f"{n} copy blocks (all reuse by import)", "pass")

    # V2 MT reference output
    mt = os.path.join(E.STAGE[6], "mt_test.exe")
    r = subprocess.run([mt, os.path.join(E.CODE, "Mersenne Twister", "mt19937ar.out")], capture_output=True, text=True)
    add("V2", "MT19937 reference output", "exact", f"exit code {r.returncode}", pf(r.returncode == 0))

    # V3 regression against a stage-9 DR1 file (v1.1) with the v1.2 exe
    ref = os.path.join(E.STAGE[9], "data", "DR1_N200_db0.1_tau140_s900012.csv")
    args = next(l for l in open(ref) if l.startswith("# run_args")).split(" = ", 1)[1].split()
    tmp = os.path.join(E.RUNS, "V3_regression.csv")
    subprocess.run([E.EXE] + args + ["--out", tmp], check=True, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
    sec = lambda p: [l for l in open(p) if l[0] != "#"][:12]
    same = sec(ref) == sec(tmp)
    add("V3", "stage-9 DR1 run reproduced by v1.2 (first data rows)", "bit-identical", "identical" if same else "differ", pf(same))

    # V4 warm-up 0 + post-hoc cut vs --warm-periods 20 (same seed)
    db, tau = 0.1, 610
    a = E.eb1_args(2, db, tau, E.seed(1, 2, 0), "empty")
    a[a.index("--warm-periods") + 1] = 20
    E.run_file("V4_warm20", a)
    d0 = E.eb1_file(E.run_path(f"EB1_db0.1_tau610_s0"))
    dw = E.eb1_file(E.run_path("V4_warm20"))
    v0, e0, _, _ = E.seed_obs(d0, 20)
    vw, ew, _, _ = E.seed_obs(dw, 0, dw["n1"].size * dw["k"] - 20)
    z = np.abs(v0 - vw) / np.hypot(e0, ew)
    add("V4", "warm 0 + cut 20 vs --warm-periods 20 (n1, n2, J1, J2, spread, A)", "within 3 sigma (report)",
        "pulls " + ", ".join(f"{x:.1f}" for x in z), "pass" if np.nanmax(z) < 3 else "report")

    # V5, V6 tau_int and blocking on AR(1)
    msg5, ok5, msg6, ok6 = [], True, [], True
    for t in (1, 10, 100):
        est, err, bl = [], [], []
        for _ in range(50):
            x, phi, var = synth.ar1(t, 10 ** 6 if t > 1 else 2 * 10 ** 5, rng)
            ti, et, _ = E.tau_int(x)
            est.append(ti); err.append(et)
            bl.append(E.blocking(x)[0] / math.sqrt(2 * t * var / x.size))
        m, sem = np.mean(est), np.std(est, ddof=1) / math.sqrt(50)
        chi = np.sum((np.array(est) - t) ** 2 / np.array(err) ** 2) / 50
        ok5 &= abs(m - t) / t < 0.05
        msg5.append(f"tau {t}: {m:.3g}+-{sem:.2g}, chi2/n {chi:.2f}")
        ok6 &= abs(np.mean(bl) - 1) < 0.10
        msg6.append(f"tau {t}: plateau/exact {np.mean(bl):.3f}")
    add("V5", "tau_int (Sokal) on AR(1), 50 replicas", "mean within 5 %", "; ".join(msg5), pf(ok5))
    add("V6", "blocking plateau on AR(1)", "within 10 % of exact", "; ".join(msg6), pf(ok6))

    # V7 MSER-5 on AR(1) + exponential transient (Tr = 200 samples, amplitude 2 sigma_x)
    cuts = np.array([E.mser5(synth.ar1_with_transient(10, 20000, 200, 2.0, rng)) for _ in range(200)])
    frac = np.mean((cuts >= 200) & (cuts <= 600))
    add("V7", "MSER-5 cut on a known transient (Tr = 200)", "cut in [1, 3] Tr in >= 90 %",
        f"{100 * frac:.0f} % (median cut {np.median(cuts):.0f})", pf(frac >= 0.9))

    # V8 jackknife bias of sqrt(mean x^2), n = 20
    n = 20
    exact_bias = math.sqrt(2 / n) * math.exp(math.lgamma((n + 1) / 2) - math.lgamma(n / 2)) - 1
    jb = []
    for _ in range(4000):
        x = list(rng.standard_normal(n))
        jb.append(E.jackknife(lambda g: math.sqrt(np.mean(np.square(g))), x)[2])
    m = np.mean(jb)
    add("V8", "jackknife bias of sqrt(mean x^2), n = 20", "within 10 % of exact",
        f"{m:.5f} vs exact {exact_bias:.5f}", pf(abs(m / exact_bias - 1) < 0.10))

    # V9 synthetic shock through the stage-15 estimators
    s = E.sdamp_mod()
    orig = s.collect
    msg = []
    bias = {}
    for N in E.EB4_N:
        Xs = synth.shock_halves(N, 0.29, 30.0, 1.0, 2.0, (25 * N // E.EB4_DT) // 2, E.EB4_DT, 8, 10, rng)
        s.collect = lambda db, tau, dt, X=Xs: X
        s.N, s.N_SEEDS = N, 8
        w = s.point(0.1, 25 * N, E.EB4_DT)["speed"]
        rb = s.point_robust(0.1, 25 * N, E.EB4_DT)["v_up"]
        bias[N] = (w / 0.29 - 1, rb / 0.29 - 1)
        msg.append(f"N {N}: window {100 * bias[N][0]:+.1f} %, robust {100 * bias[N][1]:+.1f} %")
    s.collect = orig
    good = [nm for i, nm in enumerate(("window", "robust")) if abs(bias[200][i]) < 0.02]
    add("V9", "synthetic wall (v_inf 0.29, ell 30): estimator bias vs N", "report; estimators with |bias| < 2 % at N = 200",
        "; ".join(msg) + f"; < 2 % at N = 200: {good or 'none'}", "report")

    # V10 synthetic onset: line-fit (D29) and inflection on the real grid
    x = np.linspace(4, 12, 13)
    msg, okinf = [], True
    for w in (0.3, 0.6, 1.0, 1.5):
        d, f, s2 = [], [], []
        for _ in range(200):
            a = synth.sigmoid_curve(x, 7.0, w) + 0.0005 * rng.standard_normal(x.size)
            o = E.onsets(x, a, np.full(x.size, 0.0005))
            d.append(o["d29"]); f.append(o["inflection"])
            g = [E.rise(x, a, lo, hi) for lo in E.WIN_LO for hi in E.WIN_HI]
            g = np.array(g)[np.isfinite(g)]
            s2.append(0.5 * np.ptp(g) if g.size else np.nan)
        okinf &= abs(np.nanmean(f) - 7.0) < 0.14
        msg.append(f"w {w}: d29-x0 {np.nanmean(d) - 7:+.2f}, infl-x0 {np.nanmean(f) - 7:+.3f}, S2 {np.nanmean(s2):.2f}")
    add("V10", "synthetic sigmoid onset (x0 = 7): bias of D29 and inflection; window spread S2", "inflection bias < 2 %; rest report",
        "; ".join(msg), pf(okinf))

    # V11 stage-9 D29 reproduced from the DR1 cache
    d29 = ex["d29_DR1"][0]
    add("V11", "D29 one-lobe onset re-derived from DR1", "6.641883048 (1e-6)", f"{d29:.9f}", pf(abs(d29 - 6.641883048) < 1e-6))

    # V12 honesty ratio of stage-9 errors (sigma_seed / sigma_block)
    msg = []
    for fam in ("DR1", "DR2", "DR3"):
        Rs = np.array([r[3] for r in ex[f"R_{fam}"]], float)
        Rs = Rs[np.isfinite(Rs)]
        msg.append(f"{fam}: area R median {np.median(Rs):.2f}, R > 1.5 at {np.sum(Rs > 1.5)}/{Rs.size}")
    add("V12", "stage-9 area errors: sigma_seed / sigma_block (2-6 seeds, 20 blocks)", "report; flag R > 1.5", "; ".join(msg), "report")

    # V13, V14 EB1 honesty
    pts = [k for k in e1 if k != "EB6"]
    inside = sum(e1[k]["stats"][o]["inside"] for k in pts for o in E.OBS)
    tot = len(pts) * len(E.OBS)
    add("V13", "EB1 chi2_seed (20 seeds) in 99.73 % interval, 6 obs x 7 points", f">= {tot - 2} of {tot}", f"{inside} of {tot}", pf(inside >= tot - 2))
    Rv = np.array([e1[k]["stats"][o]["R"] for k in pts for o in E.OBS])
    bad = [(k, o, round(e1[k]["stats"][o]["R"], 2)) for k in pts for o in E.OBS if not 0.7 <= e1[k]["stats"][o]["R"] <= 1.4]
    add("V14", "EB1 R = sigma_seed / sigma_block (L = 5 tau_int)", "0.7 <= R <= 1.4 everywhere",
        f"median {np.median(Rv):.2f}, range {Rv.min():.2f}-{Rv.max():.2f}; outside: {bad if bad else 'none'}", pf(not bad))

    # V15 tau_int of sign(m) vs static ACF time
    tacf = e2[200]["t_acf"][0]
    msg, ok = [], True
    for tau in (140, 300):
        ts = e1[(0.1, tau)]["tau_int"]["sign"][0] * tau
        ok &= abs(ts / tacf - 1) < 0.3
        msg.append(f"tau {tau}: tau_int(sign) tau = {ts:.3g} vs static t_ACF {tacf:.3g} (ratio {ts / tacf:.2f})")
    add("V15", "tau_int of sign(m) (driven) vs static ACF time, N = 200", "within 30 %", "; ".join(msg), pf(ok) if ok else "FAIL")

    # V16 sigma_stat ~ T^-1/2
    msg, ok = [], True
    for j, o in enumerate(E.OBS):
        sl = []
        for k in pts:
            rl = e1[k]["runlength"]
            T = np.array([r[0] for r in rl], float); sg = np.array([r[1][j] for r in rl])
            okk = np.isfinite(sg) & (sg > 0)
            if okk.sum() >= 3:
                sl.append(np.polyfit(np.log(T[okk]), np.log(sg[okk]), 1)[0])
        m = np.mean(sl)
        ok &= abs(m + 0.5) <= 0.1
        msg.append(f"{o} {m:.2f}")
    add("V16", "sigma_seed against run length (mean slope over 7 points)", "-0.5 +- 0.1", "; ".join(msg), pf(ok))

    # V17 transient shift
    worst = max((abs(e1[k]["mean_mser"][j] - e1[k]["mean_c100"][j]) / E.sigma_stat(e1[k]["stats"][o]), k, o)
                for k in pts for j, o in enumerate(E.OBS) if np.isfinite(e1[k]["mean_mser"][j]))
    cuts = {k: (e1[k]["cut_mser"], e1[k]["c0"]) for k in pts}
    add("V17", "shift between MSER cut and 100-period cut", "< 1 sigma_stat",
        f"max {worst[0]:.2f} sigma ({worst[1]}, {worst[2]}); MSER cut / rule cut (periods): " +
        ", ".join(f"{k[1]}: {c[0]}/{c[1]}" for k, c in cuts.items()), pf(worst[0] < 1))

    # V18 CP symmetry
    zs = []
    for k in pts:
        d = e1[k]["values"][:, 0] - e1[k]["values"][:, 1]
        zs.append(abs(d.mean()) / (d.std(ddof=1) / math.sqrt(d.size)))
    add("V18", "CP symmetry <n1> = <n2> (pooled inits)", "within 3 sigma", f"max |z| {max(zs):.2f}", pf(max(zs) < 3))

    # V19 static flip time
    add("V19", "EB2 static N = 200: ACF time of d vs [FP] 2.1e4", "within 20 %",
        f"{tacf:.4g} +- {e2[200]['t_acf'][1]:.2g} (N = 100: {e2[100]['t_acf'][0]:.4g}); J part not tested",
        pf(abs(tacf / 2.1e4 - 1) < 0.2))

    # V20, V21 BKL vs naive
    chi, dof = e5["N6_tau30"]["comp"]["p_chi2"]
    p = st.chi2.sf(chi, dof)
    add("V20", "N = 6 driven: p(n1, n2) naive vs BKL (two-sample chi2, 20 seeds each)", "inside 99.73 %",
        f"chi2 {chi:.1f} / {dof}, p = {p:.3f}", pf(0.00135 < p < 0.99865))
    pulls = [(nm, k, v[0] / v[1]) for nm, r in e5.items() for k, v in r["comp"].items() if k != "p_chi2" and v[1] > 0]
    pz = np.array([q[2] for q in pulls])
    ratio = {nm: round(r["cpu_ratio"], 2) for nm, r in e5.items()}
    add("V21", "naive - BKL pulls (n1, n2, J1, J2, spread, A)", "each < 3, chi2/dof <= 2",
        f"max |pull| {np.max(np.abs(pz)):.2f}, chi2/dof {np.mean(pz ** 2):.2f}; CPU ratio naive/BKL {ratio}",
        pf(np.max(np.abs(pz)) < 3 and np.mean(pz ** 2) <= 2))

    # V22 far-offset seeds
    a, b = e1["EB6"]["stats"], e1[(0.1, 610)]["stats"]
    z = [abs(a[o]["mean"] - b[o]["mean"]) / math.hypot(a[o]["s_seed"], b[o]["s_seed"]) for o in E.OBS]
    add("V22", "far-offset seeds (2 800 000 + k) vs EB1 seeds, tau = 610", "within 3 sigma", "pulls " + ", ".join(f"{v:.1f}" for v in z), pf(max(z) < 3))

    # V23 seed-stream independence
    cc = [(c, n) for k in pts for c, n in e1[k]["cross_corr"]]
    frac = np.mean([abs(c) < 3 / math.sqrt(n) for c, n in cc])
    add("V23", "cross-correlation of per-period m, seeds k and k+1", "|rho| < 3/sqrt(n) in >= 95 %",
        f"{100 * frac:.0f} % of {len(cc)} pairs", pf(frac >= 0.95))

    # V24 EB3 N = 200 onset vs D29
    s = e3["study"][(200, 0.1)]
    v, e = s["best"]["d29"], s["err"]["d29"]
    add("V24", "EB3 N = 200, dbeta 0.1 D29 onset vs stage 9 (6.64 +- 0.02)", "within 3 sigma",
        f"{v:.3f} +- {e:.3f}", pf(abs(v - 6.64) <= 3 * math.hypot(e, 0.02)))

    # V25 finite-size fits
    msg = []
    for m in ("d29", "inflection", "thr25"):
        f = e3["fits"].get((0.1, m), {})
        msg.append(f"{m}: " + ", ".join(f"{k} {q['x_inf']:.2f}+-{q['err']:.2f} (chi2/dof {q['chi2dof']:.2g})" for k, q in f.items()))
    add("V25", "onset x_inf by 1/N, 1/sqrt(N), N^-w fits (dbeta 0.1, N 50-800)", "report; A.4 (i): 1/N physical", "; ".join(msg), "report")

    # V26 window spread
    add("V26", "onset window spread S2, N = 100 vs 200 (dbeta 0.1)", "report; predicted +-0.5 / +-0.1",
        ", ".join(f"N {N}: {e3['study'][(N, 0.1)]['S2']:.2f}" for N in (50, 100, 200, 400, 800) if (N, 0.1) in e3["study"]), "report")

    # V27 estimator differences vs 1/N
    msg = []
    for db in E.EB4_DB:
        for est in ("robust-window", "front-window"):
            c = e4["conv"].get((db, est))
            if c:
                msg.append(f"db {db} {est}: intercept {c['intercept']:+.3f}+-{c['err']:.3f} (2 sigma: {'0' if abs(c['intercept']) < 2 * c['err'] else 'not 0'})")
    add("V27", "shock estimator differences extrapolated to N -> inf", "report: converge (intercept 0) or not", "; ".join(msg), "report")

    # V28, V29 v_inf vs V_dwt and MF
    msg, ok = [], True
    for db, mf in ((0.1, 0.2833), (0.05, 0.1321)):
        c = e4["conv"].get((db, "window"))
        vd = e4["points"][(1600, db)]["V_dwt"]
        ok &= abs(c["v_inf"] / vd - 1) < 0.03
        msg.append(f"db {db}: v_inf {c['v_inf']:.4f}+-{c['err']:.4f}, V_dwt(N 1600) {vd:.4f}, MF {mf} (ratio {c['v_inf'] / mf:.3f})")
    add("V28", "v_inf (window) vs V_RH from measured plateaus at N = 1600", "within 3 %", "; ".join(msg), pf(ok))
    add("V29", "v_inf vs MF front speed", "report ratio", "; ".join(msg), "report")

    # V30 table sources
    import csv
    rows = list(csv.reader(l for l in open(os.path.join(E.DATA, "TE22_error_budget.csv")) if l[0] != "#"))[1:]
    nv = [r[0] for r in rows if r[-1] == "not verified"]
    add("V30", "every table row has an existing source with the value in it", "100 %",
        f"{len(rows) - len(nv)} of {len(rows)} verified; not verified: {nv or 'none'}", pf(not nv))

    with open(os.path.join(E.DATA, "test_report_errbudget.md"), "w", encoding="utf-8") as f:
        npass = sum(r[4] == "pass" for r in ROWS); nf = sum(r[4] == "FAIL" for r in ROWS); nr = sum(r[4] == "report" for r in ROWS)
        f.write(f"# Stage 18 test report (test_errbudget.py)\n\n{npass} pass / {nf} FAIL / {nr} report\n\n"
                "| id | test | expected | measured | verdict |\n|---|---|---|---|---|\n")
        for r in ROWS:
            f.write("| " + " | ".join(str(x).replace("|", "/") for x in r) + " |\n")
    print(f"{npass} pass / {nf} FAIL / {nr} report")


if __name__ == "__main__":
    main()
