"""test_newideas.py - stage 21 tests Z1-Z20 (NEWIDEAS_2SPECIES.md §C).

Core tests (Z1-Z8) run in a few minutes on one core:  py -3.12 test_newideas.py core
Report tests (Z13-Z20) read the family outputs:       py -3.12 test_newideas.py report
Writes data/test_report_newideas.md (one line per test: id, expected, measured, verdict).
"""
import os
for _v in ("OMP_NUM_THREADS", "MKL_NUM_THREADS", "OPENBLAS_NUM_THREADS"):
    os.environ[_v] = "1"
import sys
import tempfile
from pathlib import Path
import numpy as np
import newideas as ni
import exact21 as ex

RESULTS = []          # (id, test, expected, measured, verdict)


def record(tid, test, expected, measured, verdict):
    RESULTS.append((tid, test, expected, measured, verdict))
    print(f"{tid:4s} {verdict:7s} {measured}")


def tmpdir():
    d = ni.DATA / "tmp_tests"
    d.mkdir(parents=True, exist_ok=True)
    return d


def strip_volatile(path):
    """Output lines that must agree between versions: drop program, command and CPU lines."""
    skip = ("# program", "# command", "cpu_seconds", "events_per_cpu")
    return [l for l in open(path, encoding="utf-8") if not l.startswith(skip)]


# Z1 command set: every option of v1.0-v1.2 at least once (B18 / stage-13 coverage).
Z1_CMDS = [
    "6 1 1 0.275 0.275 1 100 20000 11 --config-hist --cond --profile-blocks 4",
    "6 1 1 0.275 0.275 1 100 20000 12 --method naive --config-hist",
    "40 1 1 0.3 0.25 0.5 1000 50000 13 --init all1 --series 500 --gamma1 0.9 --gamma2 1.1 --flux",
    "6 1 1 0 0 1 0 0 14 --drive 0.275 0.1 30 --periods 200 --phase-bins 20 --strobe-times 0,7.5 --cond",
    "6 1 1 0 0 1 0 0 15 --drive 0.275 0.1 30 --periods 200 --method naive --config-hist",
    "50 1 1 0 0 1 0 0 16 --drive 0.275 0.1 500 --periods 40 --blocks 40 --phase-profile --snapshots 10 2 --init all2",
    "50 1 1 0 0 1 0 0 17 --schedule 400 100:0.2:0.3,300:0.3:0.2 --periods 20 --blocks 4 --series 2000",
    "30 1 1 0 0 0.25 0 0 18 --schedule 300 100:1:1:1:0,50:1:1:0:0,100:1:1:0:1,50:1:1:0:0 --periods 20 --flux",
    "100 1 1 0.275 0.275 1 2000 50000 19 --snapshots 5 0 --profile-blocks 5",
]


def test_Z1():
    d = tmpdir(); ok = 0
    for k, c in enumerate(Z1_CMDS):
        a, b = d / f"z1_ref_{k}.csv", d / f"z1_new_{k}.csv"
        ni.run_kmc(c.split(), a, exe=ni.REF_EXE)
        ni.run_kmc(c.split(), b)
        ok += strip_volatile(a) == strip_volatile(b)
    record("Z1", "v1.3 vs v1.2 (plain code, B18-identical) on 9 command lines",
           "bit-identical", f"{ok}/{len(Z1_CMDS)} identical", "passed" if ok == len(Z1_CMDS) else "FAILED")


def test_Z2():
    sys.path.insert(0, str(ni.CODE / "5) Two-Species TASEP Exact"))
    import tasep2_exact as e5
    dev = 0.0
    for delta in (1.0, 0.25):
        r = e5.article_rates(0.2, 0.35, delta=delta)
        ref = e5.solve(6, r, method="lu")
        L, S = ex.generator(6, 1, 1, 0.2, 0.35, delta=delta)
        p = ex.stationary(L)
        n1, n2, r1, r2 = ex.observables(S)
        dev = max(dev, abs(p @ n1 - ref["n1"]), abs(0.2 * (p @ r1[5]) - ref["J1"]),
                  np.max(abs(r1 @ p - ref["rho1"])))
    fl = e5.floquet(6, 0.275, 0.1, 30.0)
    p0, *_ , S = ex.floquet_square(6, 0.275, 0.1, 30.0)
    n1, *_ = ex.observables(S)
    dev = max(dev, abs(p0 @ n1 - fl["n1"][0]))
    record("Z2", "exact21 vs stage-5 solver, N = 6 static (delta 1, 0.25) and Floquet", "< 1e-10",
           f"max dev {dev:.1e}", "passed" if dev < 1e-10 else "FAILED")


def seeds_mean(vals):
    v = np.array(vals, float)
    return v.mean(0), v.std(0, ddof=1) / np.sqrt(len(v))


def test_Z3():
    d = tmpdir(); worst = 0.0
    for tau in (30.0, 60.0):
        e = ex.telegraph_state_means(6, 0.275, 0.1, tau)
        per = []
        for s in range(10):
            out = d / f"z3_{int(tau)}_{s}.csv"
            ni.run_kmc(f"6 1 1 0 0 1 1000 1000000 {3000 + s} --telegraph 0.275 0.1 {tau} --series 0".split(), out)
            _, sec = ni.read_sections(out)
            st, tt, n1 = (ni.col(sec, "telegraph_age", c) for c in ("state", "time", "n1_mean"))
            n1 = np.nan_to_num(n1)
            per.append([np.sum((tt * n1)[st == k]) / np.sum(tt[st == k]) for k in (0, 1)])
        m, se = seeds_mean(per)
        z = [abs(m[k] - e[k]["n1"]) / se[k] for k in (0, 1)]
        worst = max(worst, *z)
    record("Z3", "telegraph N = 6 (tau 30, 60): <n1> per drive state vs exact stationary", "within 3 sigma",
           f"max |z| = {worst:.2f}", "passed" if worst < 3 else "FAILED")


def test_Z4():
    # Static part at asymmetric exit rates (beta1 0.2, beta2 0.35): no slow n1 <-> n2 flips,
    # so the site densities are less correlated (at the symmetric point the flip mode moves all
    # sites together). The n1 - n2 mode is still slow, so 20 seeds x 2e6 (errors = seed scatter).
    d = tmpdir(); prof = []
    for s in range(20):
        out = d / f"z4_{s}.csv"
        ni.run_kmc(f"6 1 1 0.2 0.35 1 1000 2000000 {4000 + s} --slow-bond 3 0.4 --series 0".split(), out)
        _, sec = ni.read_sections(out)
        prof.append(np.r_[ni.col(sec, "profile", "rho1"), ni.col(sec, "profile", "rho2")])
    m, se = seeds_mean(prof)
    L, S = ex.generator(6, 1, 1, 0.2, 0.35, sb=3, sb_r=0.4)
    p = ex.stationary(L); _, _, r1, r2 = ex.observables(S)
    ref = np.r_[r1 @ p, r2 @ p]
    chi2 = np.mean(((m - ref) / se) ** 2)
    # driven, tau = 30: period-mean n1 vs exact
    e = ex.period_means(6, 0.275, 0.1, 30.0, sb=3, sb_r=0.4)
    nn = []
    for s in range(5):
        out = d / f"z4d_{s}.csv"
        ni.run_kmc(f"6 1 1 0 0 1 0 0 {4100 + s} --drive 0.275 0.1 30 --periods 20000 --slow-bond 3 0.4 --series 0".split(), out)
        _, sec = ni.read_sections(out)
        nn.append(ni.kv(sec, "current", "n1_mean"))
    mn, sn = seeds_mean(nn)
    z = abs(mn - e["n1"]) / sn
    ok = chi2 < 2 and z < 3
    record("Z4", "slow bond N = 6, r = 0.4: static profile (beta 0.2/0.35) chi2/dof; driven tau 30 <n1>", "chi2/dof < 2; 3 sigma",
           f"chi2/dof = {chi2:.2f} (12 sites); z = {z:.2f}", "passed" if ok else "FAILED")


def test_Z5():
    d = tmpdir(); T, K, R = 20.0, 10, 400
    xs = []
    for s in range(R):
        out = d / "z5.csv"
        ni.run_kmc(f"6 1 1 0.275 0.275 1 0 {T} {5000 + s} --second-class 1 1 --series {K}".split(), out)
        _, sec = ni.read_sections(out)
        xs.append(ni.col(sec, "series", "x1"))
    m, se = seeds_mean(xs)
    times = np.arange(K) * T / K
    ref = ex.x_transient(6, 1, 1, 0.275, 0.275, 1, times)
    z = np.abs(m[1:] - ref[1:]) / se[1:]
    # one tagged particle, N = 5 static (asymmetric exits): both profiles vs exact. (Two tagged
    # particles can deadlock an open lattice: X2 on site 1 and X1 on site N block both entries
    # when the lattice holds no particle that can move them; the families use k = 1 only.)
    prof = []
    for s in range(20):
        out = d / f"z5b_{s}.csv"
        ni.run_kmc(f"5 1 1 0.2 0.35 1 1000 2000000 {5500 + s} --second-class 1 3 --series 0".split(), out)
        _, sec = ni.read_sections(out)
        prof.append(np.r_[ni.col(sec, "profile", "rho1"), ni.col(sec, "profile", "rho2")])
    mp, sp_ = seeds_mean(prof)
    L, S = ex.generator(5, 1, 1, 0.2, 0.35, n_x=1)
    p = ex.stationary(L); _, _, r1, r2 = ex.observables(S)
    chi2 = np.mean(((mp - np.r_[r1 @ p, r2 @ p]) / sp_) ** 2)
    ok = z.max() < 3.5 and chi2 < 2
    record("Z5", "second class N = 6: <x1(t)> transient (9 times, 400 runs); N = 5 one X static profiles (beta 0.2/0.35, 20 seeds)",
           "within 3 sigma (max of 9 < 3.5); chi2/dof < 2", f"max |z| = {z.max():.2f}; chi2/dof = {chi2:.2f}",
           "passed" if ok else "FAILED")


def test_Z6():
    d = tmpdir(); worst = 0.0
    for delta in (0.25, 2.0):
        e = ex.period_means(6, 0.275, 0.1, 30.0, delta=delta)
        vals = []
        for s in range(5):
            out = d / f"z6_{delta}_{s}.csv"
            ni.run_kmc(f"6 1 1 0 0 {delta} 0 0 {6000 + s} --drive 0.275 0.1 30 --periods 20000 --series 0".split(), out)
            _, sec = ni.read_sections(out)
            vals.append([ni.kv(sec, "current", "n1_mean"), ni.kv(sec, "current", "J1_exit")])
        m, se = seeds_mean(vals)
        worst = max(worst, abs(m[0] - e["n1"]) / se[0], abs(m[1] - e["J1"]) / se[1])
    record("Z6", "delta 0.25, 2 at N = 6, tau 30: <n1>, J1 vs exact Floquet", "within 3 sigma",
           f"max |z| = {worst:.2f}", "passed" if worst < 3 else "FAILED")


def dw_var_rate(a, b):
    """Domain-wall / Ferrari-Fontes: Var x / t = [a(1-a) + b(1-b)] / (1 - a - b)."""
    return (a * (1 - a) + b * (1 - b)) / (1 - a - b)


def second_class_walk(a, b, seeds, N=600, T=1e6, K=100000, t_skip=2e4, lags=(50, 100, 200, 400), margin=150):
    """One species (alpha2 = 0) from the empty lattice; X1 inserted at N/2 is drawn into the
    domain wall. Displacements over non-overlapping windows after t_skip, kept only when the
    window starts >= margin sites from both ends (the wall reflects at the ends); pooled
    over seeds. Returns {lag: (mean, var, n)}, the time grid and the trajectories."""
    d = tmpdir(); incs = {lag: [] for lag in lags}; xt = []
    for s in range(seeds):
        out = d / f"z78_{a}_{b}_{N}_{s}.csv"
        if not out.exists():
            ni.run_kmc(f"{N} {a} 0 {b} 0 1 0 {T} {7000 + s} --second-class 1 {N // 2} --series {K}".split(), out)
        _, sec = ni.read_sections(out)
        x = ni.col(sec, "series", "x1"); t = ni.col(sec, "series", "t")
        xt.append(x)
        x0 = x[t >= t_skip]
        dt = T / K
        for lag in lags:
            k = int(round(lag / dt)); w = x0[::k]
            ok = (w[:-1] >= margin) & (w[:-1] <= N - margin)
            incs[lag].append(np.diff(w)[ok])
    res = {lag: (np.concatenate(v).mean(), np.concatenate(v).var(ddof=1), sum(len(u) for u in v))
           for lag, v in incs.items()}
    return res, np.arange(K) * T / K, np.array(xt)


def test_Z7():
    res, _, _ = second_class_walk(0.2, 0.2, seeds=12)
    lags = np.array(sorted(res), float); var = np.array([res[l][1] for l in sorted(res)])
    n = np.array([res[l][2] for l in sorted(res)]); se_var = var * np.sqrt(2.0 / (n - 1))
    A = np.vstack([lags, np.ones_like(lags)]).T; w = 1 / se_var
    coef, *_ = np.linalg.lstsq(A * w[:, None], var * w, rcond=None)
    cov = np.linalg.inv((A * w[:, None]).T @ (A * w[:, None]))
    slope, sslope = coef[0], np.sqrt(cov[0, 0])
    l_max = max(res); v = res[l_max][0] / l_max; sv = np.sqrt(res[l_max][1] / res[l_max][2]) / l_max
    ref = dw_var_rate(0.2, 0.2)
    ok = abs(slope - ref) / ref < 0.10 and abs(v) < 3 * sv
    record("Z7", "one species alpha = beta = 0.2, N = 600, windows >= 150 sites from the ends: drift V, slope of Var x vs lag",
           f"V = 0; slope {ref:.3f} within 10 %", f"V = {v:.4f} +- {sv:.4f}; slope = {slope:.3f} +- {sslope:.3f}",
           "passed" if ok else "FAILED")


def test_Z8():
    # spec Z8 (alpha 0.2, beta 0.3, V = +0.1) mirrored to alpha 0.3, beta 0.2 (V = -0.1):
    # the wall then moves away from the nearby right end, giving a 10x longer window.
    res, t, xt = second_class_walk(0.3, 0.2, seeds=12, N=2000, T=1.2e4, K=1200, t_skip=3000.0, lags=(1000,), margin=0)
    m = xt.mean(0); sel = (t >= 3000) & (t <= 1.2e4)
    per = [np.polyfit(t[sel], x[sel], 1)[0] for x in xt]
    V, sV = np.mean(per), np.std(per, ddof=1) / np.sqrt(len(per))
    ok = abs(V + 0.1) < 3 * sV
    record("Z8", "one species alpha 0.3, beta 0.2 (mirror of spec values): wall drift",
           "V = beta - alpha = -0.1 within 3 sigma", f"V = {V:.4f} +- {sV:.4f}", "passed" if ok else "FAILED")


def test_Z9():
    d = tmpdir()
    a, b = d / "z9a.csv", d / "z9b.csv"
    ni.run_kmc("50 1 1 0.275 0.275 1 1000 50000 9001".split(), a)
    ni.run_kmc("50 1 1 0.275 0.275 1 1000 50000 9001 --slow-bond 25 1".split(), b)
    same = strip_volatile(a) == strip_volatile(b)
    # telegraph with tau = 1e9 never switches: same physics as static beta1 = 0.175, beta2 = 0.375
    vals_t, vals_s = [], []
    for s in range(5):
        ni.run_kmc(f"20 1 1 0 0 1 1000 200000 {9100 + s} --telegraph 0.275 0.1 1e9 --series 0".split(), a)
        ni.run_kmc(f"20 1 1 0.175 0.375 1 1000 200000 {9200 + s} --series 0".split(), b)
        vals_t.append(ni.kv(ni.read_sections(a)[1], "current", "n1_mean"))
        vals_s.append(ni.kv(ni.read_sections(b)[1], "current", "n1_mean"))
    mt, st = seeds_mean(vals_t); ms, ss = seeds_mean(vals_s)
    z = abs(mt - ms) / np.hypot(st, ss)
    ok = same and z < 3
    record("Z9", "--slow-bond b 1 vs no option; telegraph tau = 1e9 vs static (N 20)", "bit-identical; 3 sigma",
           f"identical = {same}; z = {z:.2f}", "passed" if ok else "FAILED")


def test_Z12():
    d = tmpdir(); out = d / "z12.csv"
    tau = 200.0
    ni.run_kmc(f"20 1 1 0 0 1 1000 2000000 1201 --telegraph 0.275 0.1 {tau} --series 0".split(), out)
    _, sec = ni.read_sections(out)
    dur = ni.col(sec, "dwells", "duration")
    from scipy import stats
    p = stats.kstest(dur / (tau / 2), "expon").pvalue
    m, se = dur.mean(), dur.std(ddof=1) / np.sqrt(len(dur))
    ok = abs(m - tau / 2) < 3 * se and p > 0.01
    record("Z12", "telegraph dwell lengths (N 20, tau 200, ~2e4 dwells)", "mean tau/2 within 3 sigma; KS p > 0.01",
           f"mean = {m:.2f} +- {se:.2f}; KS p = {p:.2f}", "passed" if ok else "FAILED")


def _fmt(x, e=None, nd=3):
    if x is None or (isinstance(x, float) and not np.isfinite(x)):
        return "n/a"
    return f"{x:.{nd}f}" if e is None else f"{x:.{nd}f} +- {e:.{nd}f}"


def test_Z10():
    """SC perturbation: spread and J1 with one tagged X1 vs the control runs without it."""
    pa = ni.protA(); worst = 0.0; lines = []
    for db in ni.SC_DB:
        for n in ni.SC_N[:2]:
            vals = {}
            for fam in ("SC", "SCC"):
                ps = [ni.RAW / fam / f"{fam}_db{db:g}_N{n}_s{k}.csv" for k in range(ni.SC_SEEDS)]
                ps = [p for p in ps if p.exists()]
                sp_ = [pa.one_run(pa.read(str(p)), n)["spread"] for p in ps]
                cur = [ni.read_sections(p)[1] for p in ps]
                j1 = [ni.kv(c, "current", "J1_exit") for c in cur]
                n1 = [ni.kv(c, "current", "n1_mean") for c in cur]
                n2 = [ni.kv(c, "current", "n2_mean") for c in cur]
                vals[fam] = (seeds_mean(sp_), seeds_mean(j1), seeds_mean(n1), seeds_mean(n2))
            z = [abs(vals["SC"][q][0] - vals["SCC"][q][0]) / np.hypot(vals["SC"][q][1], vals["SCC"][q][1]) for q in range(4)]
            worst = max(worst, *z[:3])
            lines.append(f"db {db:g} N {n}: z(spread, J1, n1) = {z[0]:.1f}, {z[1]:.1f}, {z[2]:.1f}; "
                         f"n2 shift {vals['SC'][3][0] - vals['SCC'][3][0]:+.2f} +- {np.hypot(vals['SC'][3][1], vals['SCC'][3][1]):.2f}")
    record("Z10", "SC perturbation: spread, J1, n1 with vs without X1 (N 100, 200; db 0.1, 0.05); n2 shift reported",
           "within 2 sigma", f"max |z| = {worst:.2f}. " + " | ".join(lines), "passed" if worst < 2 else "FAILED")


def test_Z11():
    pf = ni.mf_telegraph_pf((0.1, 5.0, 400, 5, ni.N_QUICK))
    se = np.sqrt(0.25 / 400)
    z = abs(pf - 0.5) / se
    record("Z11", "MF telegraph PDMP fast-switching limit (tau = 5): P_f = 1/2 (state locked to one sign)",
           "within 3 sigma", f"P_f = {pf:.3f} (z = {z:.2f})", "passed" if z < 3 else "FAILED")


def test_Z13():
    """OS, largest tau: <n1 - n2> at the end of each half-period vs the static value of that leg."""
    pa = ni.protA(); d = tmpdir(); worst = 0.0; tau = ni.taus()[-1]
    for db in ni.OS_DB:
        ends = []
        for k in range(len(ni.INITS)):
            r = pa.one_run(pa.read(str(ni.RAW / "OS" / f"OS_db{db:g}_tau{tau}_s{k}.csv")), ni.N_QUICK)
            ends.append([r["d"][49], r["d"][99]])
        m, se = seeds_mean(ends)
        for j, b1 in enumerate((ni.BETA0 - db, ni.BETA0 + db)):
            st = []
            for k, init in enumerate(ni.INITS):
                out = d / f"z13_{db:g}_{j}_{k}.csv"
                if not out.exists():
                    ni.run_kmc(f"100 1 1 {b1} {ni.BETA0} 1 50000 2000000 {13000 + 10 * j + k} --init {init} --series 0".split(), out)
                st.append(ni.kv(ni.read_sections(out)[1], "current", "n1_minus_n2"))
            ms, ss = seeds_mean(st)
            worst = max(worst, abs(m[j] - ms) / np.hypot(se[j], ss))
    record("Z13", "OS tau/N = 50: n1 - n2 at the end of each half-period vs static run of that leg (both db)",
           "within 3 sigma", f"max |z| = {worst:.2f}", "passed" if worst < 3 else "FAILED")


def test_Z14():
    """DL code path at delta = 1 reproduces [PA] SP1 (spread, tau = 970, db 0.1)."""
    pa = ni.protA(); d = tmpdir(); tau = 970
    warm, per = pa.lengths(ni.N_QUICK, tau); sp_ = []
    for k, init in enumerate(ni.INITS):
        out = d / f"z14_{k}.csv"
        if not out.exists():
            a = pa.args_drive(ni.N_QUICK, ni.BETA0, 0.1, tau, 14000 + k, init, warm, per)
            ni.run_kmc(a, out)
        sp_.append(pa.one_run(pa.read(str(out)), ni.N_QUICK)["spread"])
    m, se = seeds_mean(sp_)
    ref = [r for r in ni.read_csv(ni.CODE / "15) Two Species Drive Amplitude" / "data" / "SP1_summary.csv")
           if abs(r["dbeta"] - 0.1) < 1e-9 and int(r["tau"]) == tau][0]
    z = abs(m - ref["spread"]) / np.hypot(se, ref["spread_err"])
    record("Z14", "delta = 1, tau = 970, db 0.1 (3 new seeds) vs SP1 spread", "within 3 sigma",
           f"{m:.2f} +- {se:.2f} vs {ref['spread']:.2f} +- {ref['spread_err']:.2f} (z = {z:.2f})", "passed" if z < 3 else "FAILED")


def onset_text(fam):
    p = ni.DATA / "onsets_newideas.txt"
    if not p.exists():
        return "n/a"
    return "; ".join(l.strip().split("; onset")[0] for l in open(p, encoding="utf-8") if l.startswith(fam + " "))


def test_report_lines():
    tg = ni.read_csv(ni.DATA / "TG_summary.csv") if (ni.DATA / "TG_summary.csv").exists() else []
    if tg:
        ok = [r for r in tg if np.isfinite(r["Pf_renewal"])]
        chi = np.mean([((r["Pf"] - r["Pf_renewal"]) / np.hypot(r["Pf_err"], r["Pf_renewal_err"])) ** 2 for r in ok]) if ok else np.nan
        record("Z15", "H1a renewal prediction vs telegraph P_f", "report", f"chi2/dof = {chi:.1f} over {len(ok)} points", "report")
        txt = "; ".join(f"db {db:g}: Qd {min(r['Qd'] for r in tg if r['dbeta'] == db):.3f}-{max(r['Qd'] for r in tg if r['dbeta'] == db):.3f}"
                        for db in ni.TG_DB)
        record("Z16", "H1b letters under the telegraph drive (dwell-mean |m| range)", "report", txt, "report")
    sc = ni.read_csv(ni.DATA / "SC_summary.csv") if (ni.DATA / "SC_summary.csv").exists() else []
    if sc:
        txt = "; ".join(f"db {r['dbeta']:g} N {r['N']:.0f}: v2c {_fmt(r['v2c'], r['v2c_err'])}, v_dw {_fmt(r.get('v_dw'))}, "
                        f"D {_fmt(r['D'], r['D_err'])}, D_dw {_fmt(r.get('D_dw'))}" for r in sc)
        record("Z17", "H3a/H3b second-class speed and diffusion vs DW theory", "report", txt, "report")
    record("Z18", "H4 onset vs r; H7 one-species drive onset", "report", onset_text("SB") + " | " + onset_text("OS"), "report")
    tk = ni.read_csv(ni.DATA / "DLS_tauK.csv") if (ni.DATA / "DLS_tauK.csv").exists() else []
    record("Z19", "H10 onset vs delta; tau_K(delta)", "report",
           onset_text("DL") + " | tau_K: " + ", ".join(f"d {r['delta']:g}: {r['tau_K']:.3g}+-{r['tau_K_err']:.2g}" for r in tk), "report")
    p = ni.DATA / "N5_letters.csv"
    if p.exists():
        record("Z20", "N5 collapse of the spread vs tau v/N (SP1)", "report", open(p, encoding="utf-8").readline().split("; ", 1)[1].strip(), "report")


REPORT = [test_Z10, test_Z11, test_Z13, test_Z14, test_report_lines]


def write_report(path):
    with open(path, "w", encoding="utf-8") as f:
        f.write("# Stage 21 test report (test_newideas.py)\n\n| ID | test | expected | measured | verdict |\n|---|---|---|---|---|\n")
        for r in RESULTS:
            f.write("| " + " | ".join(r) + " |\n")


CORE = [test_Z1, test_Z2, test_Z3, test_Z4, test_Z5, test_Z6, test_Z7, test_Z8, test_Z9, test_Z12]

if __name__ == "__main__":
    which = sys.argv[1] if len(sys.argv) > 1 else "core"
    tests = CORE if which == "core" else REPORT if which == "report" else CORE + REPORT if which == "all" else \
        [globals()[f"test_{w}"] for w in which.split(",")]
    for t in tests:
        t()
    ni.DATA.mkdir(exist_ok=True)
    write_report(ni.DATA / ("test_report_newideas.md" if which == "all" else f"test_report_{which.replace(',', '_')}.md"))
