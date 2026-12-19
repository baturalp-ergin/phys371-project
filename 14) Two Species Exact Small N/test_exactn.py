"""test_exactn.py - stage 14 tests X1-X12 (exact checks), sensitivity demonstrations, R1-R8 (reports from the
scan CSVs) and K1   [EXACTN_2SPECIES.md Part D].

Writes data/test_report_exactn.md. Run after the scans:  py -3.12 test_exactn.py
"""

import os

for _v in ("OMP_NUM_THREADS", "MKL_NUM_THREADS", "OPENBLAS_NUM_THREADS"):
    os.environ.setdefault(_v, "1")

import sys
import time

import numpy as np
import scipy.linalg as sla

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import exactn as X                                       # noqa: E402

ex = X.ex
RESULTS = []                                             # (id, description, kind, expected, measured, verdict)


def record(tid, desc, kind, expected, measured, ok):
    verdict = "report" if ok is None else ("pass" if ok else "FAIL")
    RESULTS.append((tid, desc, kind, expected, measured, verdict))
    print(f"{tid:5s} {verdict:6s} {measured}", flush=True)


# =============================================================================
# X1-X6: Floquet
# =============================================================================

def e4_reference():
    """tau -> (spread, |A1|) from the stage-5 header lines of E4_floquet_N6_db0.100.csv."""
    path = os.path.join(HERE, "..", "5) Two-Species TASEP Exact", "data", "E4_floquet_N6_db0.100.csv")
    ref = {}
    with open(path) as f:
        for line in f:
            if line.startswith("# tau = "):
                tau = float(line.split("tau = ")[1].split(":")[0])
                spread = float(line.split("spread = ")[1].split(",")[0])
                A = float(line.split("lobe areas = ")[1].split(",")[0])
                ref[tau] = (spread, abs(A))
    return ref


def test_X1():
    ref = e4_reference()
    worst = 0.0
    for tau, (s, A) in ref.items():
        for sparse in (False, True):
            F = X.floquet_phase(6, 0.275, 0.1, tau, force_sparse=sparse)
            worst = max(worst, abs(F["spread"] / s - 1), abs(abs(F["A1"]) / A - 1), abs(F["A1"] + F["A2"]) / A)
    record("X1", "stage-5 E4 spread and lobe areas, N = 6, tau = 10..120, dense and sparse H", "exact",
           "<= 1e-9 rel", f"max rel dev {worst:.1e}", worst <= 1e-9)


def test_X2():
    worst = 0.0
    for N, tau, sparse in ((6, 30.0, False), (6, 120.0, False), (8, 48.0, True), (8, 16.0, True)):
        F = X.floquet_phase(N, 0.275, 0.1, tau)
        G = ex.floquet(N, 0.275, 0.1, tau)
        worst = max(worst, np.max(np.abs(F["P0"] - G["P0"])), np.max(np.abs(F["n1"] - G["n1"])) / N,
                    np.max(np.abs(F["var2"] - G["var2"])) / N ** 2)
    record("X2", "H map vs folder-5 floquet() (M map): P0, <n1>(t_i), Var n2(t_i); N = 6 dense, N = 8 sparse",
           "exact", "<= 1e-9", f"max dev {worst:.1e}", worst <= 1e-9)


def test_X3():
    N, tau = 5, 20.0
    L1 = X.tilted_generator(N, 0.275, 0.1)
    S = ex.cp_permutation(N)
    A = L1.toarray()
    A2 = A[np.ix_(S, S)]                                 # L2 = S L1 S
    M = sla.expm(A2 * tau / 2) @ sla.expm(A * tau / 2)
    mu = np.sort_complex(np.linalg.eigvals(M))
    eta, _, _ = X.half_map_dense(N, L1, tau)
    mu2 = np.sort_complex(eta ** 2)
    big = np.abs(mu) > 1e-6                              # tiny eigenvalues are round-off
    dev = np.max(np.abs(np.sort(np.abs(mu))[::-1][:20] - np.sort(np.abs(mu2))[::-1][:20]))
    lead = np.max(np.abs(np.sort_complex(mu[big]) - np.sort_complex(mu2[np.abs(mu2) > 1e-6])))
    record("X3", "Floquet multipliers mu = eta^2 (dense M vs dense H), N = 5, tau = 20", "exact", "<= 1e-10",
           f"20 leading |mu| {dev:.1e}; all |mu| > 1e-6: {lead:.1e}", max(dev, lead) <= 1e-10)


def test_X4():
    N, tau = 7, 21.0
    L1 = X.tilted_generator(N, 0.275, 0.1)
    ed, _, _ = X.half_map_dense(N, L1, tau)
    es, _, _ = X.half_map_sparse(N, L1, tau, k=6)
    key = lambda z: (-round(abs(z), 8), z.imag)
    ed, es = sorted(ed[:6], key=key), sorted(es[:6], key=key)
    dev = max(abs(a - b) for a, b in zip(ed[:5], es[:5]))   # the 6th may belong to a pair split by k = 6
    record("X4", "dense vs sparse (ARPACK) H spectrum, 5 leading eta, N = 7, tau = 21", "xcheck", "<= 1e-8",
           f"{dev:.1e}", dev <= 1e-8)


def test_X5():
    worst = 0.0
    for N in (6, 8):
        s0 = X.static_spread(N, X.static_generator(N, 0.275))
        for db in (0.05, 0.1):
            F = X.floquet_phase(N, 0.275, db, 0.01 * N)
            worst = max(worst, abs(F["spread"] / s0 - 1))
    record("X5", "tau -> 0 limit: spread(tau = 0.01 N) = static spread at beta0, N = 6, 8, both dbeta", "exact limit",
           "<= 1e-3 rel", f"max rel dev {worst:.1e}", worst <= 1e-3)


def test_X6():
    N, out = 6, []
    for db in (0.05, 0.1):
        sinf = X.static_spread(N, X.tilted_generator(N, 0.275, db))
        g = [X.floquet_phase(N, 0.275, db, f * N)["spread"] ** 2 - sinf ** 2 for f in (200.0, 400.0)]
        out.append(g[0] / g[1])
    ok = all(abs(r - 2) <= 0.1 for r in out)
    record("X6", "tau -> inf: (spread^2 - spread_inf^2) ratio at tau = 200N and 400N, N = 6", "sanity", "2 +- 0.1",
           ", ".join(f"{r:.4f}" for r in out), ok)


# =============================================================================
# X7-X8: spectrum and pulse
# =============================================================================

def test_X7():
    N = 7
    L = X.static_generator(N, 0.275)
    lam = np.linalg.eigvals(L.toarray())
    conj = np.max(np.abs(np.sort_complex(lam) - np.sort_complex(lam.conj())))
    tr = abs(lam.sum().real - L.diagonal().sum()) / abs(L.diagonal().sum())
    lam0 = np.min(np.abs(lam))
    import scipy.sparse as sp
    import scipy.sparse.linalg as spla
    omega = np.max(np.abs(L.diagonal()))
    mu = spla.eigs(sp.identity(L.shape[0], format="csc") + L / omega, k=8, which="LM", v0=np.ones(L.shape[0]),
                   tol=1e-12, return_eigenvectors=False)
    la = omega * (mu - 1)
    key = lambda z: (-round(z.real, 8), z.imag)
    ld = sorted(lam, key=key)[:6]
    la = sorted(la, key=key)[:6]
    arp = max(abs(a - b) for a, b in zip(ld, la))
    worst = max(conj, tr, lam0, arp)
    record("X7", "static spectrum N = 7: conjugate pairs, sum = trace, lambda0 = 0, dense vs ARPACK (6 slowest)",
           "exact", "<= 1e-9", f"conj {conj:.1e}, trace {tr:.1e}, lambda0 {lam0:.1e}, ARPACK {arp:.1e}",
           worst <= 1e-9)


def test_X8():
    t, dn1, _ = X.pulse_response(6)
    t2, tot, re_p, cx_p, lam, w = X.pulse_modes(6)
    dev = max(np.max(np.abs(dn1 - tot)), np.max(np.abs(re_p + cx_p - tot)))
    record("X8", "pulse response N = 6: expm_multiply transient vs eigenmode reconstruction", "xcheck", "<= 1e-8",
           f"{dev:.1e}", dev <= 1e-8)


# =============================================================================
# X9-X10: flux
# =============================================================================

def test_X9():
    worst = {"div": 0.0, "tot": 0.0, "cp": 0.0}
    for N in range(4, 11):
        F = X.flux_exact(N, 0.275)
        scale = max(np.max(F["fx"][k]) for k in ("in1", "out1", "in2", "out2"))   # gross event rate
        worst["div"] = max(worst["div"], np.max(np.abs(X.divergence(F["K1"], F["K2"]))) / scale)
        worst["tot"] = max(worst["tot"], abs(F["total"]) / scale)
        worst["cp"] = max(worst["cp"], np.max(np.abs(F["om"] + F["om"].T)) / scale)
    ok = max(worst.values()) <= 1e-11       # 1e-11: round-off of LU/ARPACK P amplified by cond(L); coordinator 17 Dec
    record("X9", "exact flux N = 4..10: divergence per cell, sum of curl, CP antisymmetry om = -om^T (scaled by the largest gross event rate)",
           "exact", "<= 1e-11", ", ".join(f"{k} {v:.1e}" for k, v in worst.items()), ok)


def recount_K(N, beta):
    """Independent K1, K2 from every off-diagonal element of the generator: transition c -> c' changes
    (n1, n2) by (+1, 0), (-1, 0), (0, +1) or (0, -1); add L[c', c] P(c) to the bond it crosses."""
    L = X.static_generator(N, beta)
    P = X.stationary(L)
    n1, n2 = X.numbers(N)
    Lc = L.tocoo()
    m = Lc.row != Lc.col
    src, tgt, rate = Lc.col[m], Lc.row[m], Lc.data[m] * P[Lc.col[m]]
    K1 = np.zeros((N + 2, N + 2))
    K2 = np.zeros((N + 2, N + 2))
    d1, d2 = n1[tgt] - n1[src], n2[tgt] - n2[src]
    up1, dn1 = (d1 == 1) & (d2 == 0), (d1 == -1) & (d2 == 0)
    up2, dn2 = (d2 == 1) & (d1 == 0), (d2 == -1) & (d1 == 0)
    np.add.at(K1, (n1[src[up1]], n2[src[up1]]), rate[up1])
    np.add.at(K1, (n1[tgt[dn1]], n2[tgt[dn1]]), -rate[dn1])
    np.add.at(K2, (n1[src[up2]], n2[src[up2]]), rate[up2])
    np.add.at(K2, (n1[tgt[dn2]], n2[tgt[dn2]]), -rate[dn2])
    return K1, K2


def test_X10():
    F = X.flux_exact(6, 0.275)
    K1, K2 = recount_K(6, 0.275)
    dev = max(np.max(np.abs(K1 - F["K1"])), np.max(np.abs(K2 - F["K2"])))
    ref = X.cround().static_flux_expectation(6, ex.article_rates(0.275, 0.275))
    own = X.flux_expectation(6, ex.article_rates(0.275, 0.275))
    dev2 = max(np.max(np.abs(ref[k] - own[k])) for k in ("P", "in1", "out1", "in2", "out2"))
    record("X10", "flux N = 6: currents vs independent recount from the generator; flux_expectation vs stage-13 "
           "static_flux_expectation", "exact", "<= 1e-14", f"{dev:.1e}, {dev2:.1e}", max(dev, dev2) <= 1e-14)


# =============================================================================
# X11-X12: three-state model
# =============================================================================

def test_X11():
    worst, pos = 0.0, True
    for N in (6, 8):
        for db in (0.05, 0.1):
            M = X.three_state_model(N, 0.275, db)
            Q = M["Q_spec"]
            w, V = np.linalg.eig(Q)
            p = V[:, np.argmin(np.abs(w))].real
            p /= p.sum()
            lam = np.sort(-w.real)
            worst = max(worst, np.max(np.abs(p - M["pi"])), abs(lam[1] / M["E1"] - 1))
            pos = pos and min(M["rates"]) > 0
    record("X11", "three-state spectral lumping reproduces pi_X and E1 of the exact chain; rates > 0 (N = 6, 8)",
           "exact", "<= 1e-10", f"{worst:.1e}, rates positive: {pos}", worst <= 1e-10 and pos)


def test_X12():
    M = X.three_state_model(6, 0.275, 0.1)
    a, b, c, e = M["static_rates"]
    Q0 = X.chain_generator(a, b, c, e)
    dsym = np.array([1.5, 0.0, -1.5])
    d, p0 = X.three_state_floquet(Q0, dsym, 30.0)
    w, V = np.linalg.eig(Q0)
    ps = V[:, np.argmin(np.abs(w))].real
    ps /= ps.sum()
    dev1 = max(np.max(np.abs(p0 - ps)), np.max(np.abs(d)))
    Q1 = M["Q_spec"]
    Pi = np.array([2, 1, 0])
    Q2 = Q1[np.ix_(Pi, Pi)]
    tau = 30.0
    M3 = sla.expm(Q2 * tau / 2) @ sla.expm(Q1 * tau / 2)
    w, V = np.linalg.eig(M3)
    pm = V[:, np.argmin(np.abs(w - 1))].real
    pm /= pm.sum()
    _, p0 = X.three_state_floquet(Q1, M["dbar"], tau)
    dev2 = np.max(np.abs(p0 - pm))
    record("X12", "three-state Floquet: symmetric Q gives the static state and <d> = 0; P0 of H3 = P0 of M3", "exact",
           "<= 1e-12", f"{dev1:.1e}, {dev2:.1e}", max(dev1, dev2) <= 1e-12)


# =============================================================================
# Sensitivity demonstrations (temp only, nothing written)
# =============================================================================

def sensitivity():
    out = []
    # (1) H without S: its +1 eigenvector is the static state of L1 -> X1 must fail
    L1 = X.tilted_generator(6, 0.275, 0.1)
    E = sla.expm(L1.toarray() * 5.0)
    w, V = np.linalg.eig(E)
    P = V[:, np.argmin(np.abs(w - 1))].real
    P /= P.sum()
    m1, m2, v1, v2 = X.moments(P[None, :], 6)
    s = float(np.sqrt(v1[0] + v2[0]))
    out.append(f"(1) no S: spread {s:.5f} vs E4 2.44199 -> X1 {'fails' if abs(s / 2.4419928626879455 - 1) > 1e-9 else 'PASSES (bad)'}")
    # (2) a and b swapped in the lumping -> pi wrong
    M = X.three_state_model(6, 0.275, 0.1)
    a, b, c, e = M["rates"]
    Q = X.chain_generator(b, a, c, e)
    w, V = np.linalg.eig(Q)
    p = V[:, np.argmin(np.abs(w))].real
    p /= p.sum()
    dev = np.max(np.abs(p - M["pi"]))
    out.append(f"(2) a <-> b: pi dev {dev:.2e} -> X11 {'fails' if dev > 1e-10 else 'PASSES (bad)'}")
    # (3) out1 attributed to the target cell (n1 - 1) instead of the source -> divergence
    cr = X.cround()
    N = 6
    fx = cr.static_flux_expectation(N, ex.article_rates(0.275, 0.275))
    out1 = np.zeros_like(fx["out1"])
    out1[:-1, :] = fx["out1"][1:, :]
    fl = {(a_, b_): (fx["P"][a_, b_], fx["in1"][a_, b_], out1[a_, b_], fx["in2"][a_, b_], fx["out2"][a_, b_])
          for a_ in range(N + 1) for b_ in range(N + 1 - a_)}
    K1, K2, _, _ = cr.flux_fields(fl, N, 1.0)
    dv = np.max(np.abs(X.divergence(K1, K2))) / np.max(np.abs(K1))
    out.append(f"(3) out1 from target cell: divergence {dv:.2e} -> X9 {'fails' if dv > 1e-13 else 'PASSES (bad)'}")
    ok = all("fails" in o for o in out)
    record("SENS", "sensitivity demonstrations (1)-(3)", "sanity", "each breaks its test", "; ".join(out), ok)


# =============================================================================
# R1-R8 reports from the scan CSVs (filled after the scans; see report_tests)
# =============================================================================

def report_tests():
    try:
        import report_exactn as R                         # noqa: E402  (kept separate: analysis of the scans)
    except ImportError:
        record("R*", "reports", "report", "-", "report_exactn.py not present", None)
        return
    for tid, desc, measured in R.reports():
        record(tid, desc, "report", "-", measured, None)


def test_K1():
    missing = []
    for name in ("XS15_floquet_scan.csv", "XS15_area_zero.csv", "XS16_static_spectra.csv", "XS16_pulse.csv", "XS17_flux_summary.csv",
                 "XS17_flux_N10.csv", "XS38_three_state.csv"):
        path = os.path.join(X.DATA, name)
        if not os.path.exists(path):
            missing.append(name + " (absent)")
            continue
        with open(path) as f:
            head = f.read(2000)
        if f"program: {X.PROGRAM} version {X.VERSION}" not in head or "method" not in head:
            missing.append(name)
    record("K1", "product CSV headers: program, version, rates, method", "bookkeeping", "present",
           "all present" if not missing else "missing: " + ", ".join(missing), not missing)


def write_report(seconds):
    path = os.path.join(X.DATA, "test_report_exactn.md")
    n = {v: sum(1 for r in RESULTS if r[5] == v) for v in ("pass", "FAIL", "report")}
    with open(path, "w", encoding="utf-8") as f:
        f.write(f"# Stage 14 test report (test_exactn.py, exactn.py v{X.VERSION})\n\n")
        f.write(f"{n['pass']} pass / {n['FAIL']} FAIL / {n['report']} report; {seconds:.0f} s\n\n")
        f.write("| test | description | kind | expected | measured | verdict |\n|---|---|---|---|---|---|\n")
        for r in RESULTS:
            f.write("| " + " | ".join(str(x).replace("|", "/") for x in r) + " |\n")
    print(f"{n['pass']} pass / {n['FAIL']} FAIL / {n['report']} report -> {path}")


if __name__ == "__main__":
    t0 = time.time()
    only = sys.argv[1:]
    tests = [test_X1, test_X2, test_X3, test_X4, test_X5, test_X6, test_X7, test_X8, test_X9, test_X10,
             test_X11, test_X12, sensitivity, test_K1, report_tests]
    for fn in tests:
        if only and fn.__name__.replace("test_", "") not in only:
            continue
        ts = time.time()
        fn()
        print(f"      ({time.time() - ts:.1f} s)", flush=True)
    if not only:
        write_report(time.time() - t0)
