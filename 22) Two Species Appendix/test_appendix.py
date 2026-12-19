"""test_appendix.py - tests Z1-Z20 of stage 22 (APPENDIX_2SPECIES.md C) -> data/test_report_appendix.md.
Version 1.0. Usage: py -3.12 test_appendix.py [core]   ('core' = Z1-Z5 only, no KMC data needed)
Z1, Z2 need rng_dump(.exe) (build.bat); Z5-Z20 need the runs and 'appendix.py analyse'.
"""
import math
import os
import pickle
import subprocess
import sys

for _v in ("OMP_NUM_THREADS", "MKL_NUM_THREADS", "OPENBLAS_NUM_THREADS"):
    os.environ[_v] = "1"
import numpy as np                                          # noqa: E402

sys.dont_write_bytecode = True
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import appendix as A                                        # noqa: E402
import exact_lk as E                                        # noqa: E402

ROWS = []
REF_ABS_N50 = 9.95                                          # stage 18 TE23 abs0.005 onset, N = 50, dbeta 0.1 (± 0.03)
V_SHOCK = 0.29                                              # steady shock speed (stages 9, 18)


def add(tid, test, expected, measured, verdict, kind):
    ROWS.append((tid, test, expected, measured, verdict, kind))
    print(f"{tid}: {verdict}  {measured}")


def pf(ok):
    return "pass" if ok else "FAIL"


def z(a, b):
    return (a[0] - b[0]) / math.hypot(a[1], b[1]) if a[1] > 0 or b[1] > 0 else 0.0


# ----------------------------------------------------------------------------- Z1, Z2 RNG
def xoshiro_py(seed, n):
    M = (1 << 64) - 1
    x, s = seed & M, []
    for _ in range(4):
        x = (x + 0x9E3779B97F4A7C15) & M
        zz = x
        zz = ((zz ^ (zz >> 30)) * 0xBF58476D1CE4E5B9) & M
        zz = ((zz ^ (zz >> 27)) * 0x94D049BB133111EB) & M
        s.append(zz ^ (zz >> 31))
    rotl = lambda v, k: ((v << k) | (v >> (64 - k))) & M
    out = []
    for _ in range(n):
        r = (rotl((s[1] * 5) & M, 7) * 9) & M
        t = (s[1] << 17) & M
        s[2] ^= s[0]; s[3] ^= s[1]; s[1] ^= s[2]; s[0] ^= s[3]; s[2] ^= t; s[3] = rotl(s[3], 45)
        out.append((r >> 11) * 2.0 ** -53)
    return np.array(out)


def dump(seed, n):
    exe = os.path.join(HERE, "rng_dump" + A.EXT)
    txt = subprocess.run([exe, str(seed), str(n)], check=True, capture_output=True, text=True).stdout
    return np.array([float(v) for v in txt.split()])


def z1_z2():
    try:
        same = all(np.array_equal(dump(sd, 10_000), xoshiro_py(sd, 10_000)) for sd in (1, 2))
        add("Z1", "rng_alt first 1e4 outputs vs Python xoshiro256** (seeds 1, 2)", "bit-identical",
            "identical" if same else "differ", pf(same), "exact")
        u = dump(12345, 1_000_000)
        n = len(u)
        zm = (u.mean() - 0.5) / math.sqrt(1 / 12 / n)
        zv = (u.var() - 1 / 12) / math.sqrt(1 / 180 / n)          # var of (u - 1/2)^2 = 1/180
        r1 = np.corrcoef(u[:-1], u[1:])[0, 1] * math.sqrt(n)
        from scipy.stats import chi2
        cnt = np.bincount((u * 100).astype(int), minlength=100)
        c2 = ((cnt - n / 100) ** 2 / (n / 100)).sum()
        p = chi2.sf(c2, 99)
        ok = max(abs(zm), abs(zv), abs(r1)) < 4 and p > 1e-3
        add("Z2", "alt RNG 1e6 u: mean, variance, lag-1 corr (z), 100-bin chi2", "|z| < 4; p > 1e-3",
            f"z = {zm:.2f}, {zv:.2f}, {r1:.2f}; p = {p:.3f}", pf(ok), "conv")
    except (OSError, subprocess.CalledProcessError) as exc:
        add("Z1", "rng_alt vs Python", "bit-identical", f"rng_dump missing ({exc.__class__.__name__})", "not tested", "exact")
        add("Z2", "alt RNG moments", "|z| < 4", "rng_dump missing", "not tested", "conv")


# ----------------------------------------------------------------------------- Z3, Z4 exact
def z3_z4():
    X = E.exact2()
    a, b = E.static(4, A.B0), X.solve(4, X.article_rates(A.B0, A.B0))
    f, g = E.floquet(4, A.B0, A.DB, 30.0), X.floquet(4, A.B0, A.DB, 30.0)
    d = max(abs(a["J1"] - b["J1"]), np.abs(a["rho1"] - b["rho1"]).max(), np.abs(f["n1"] - g["n1"]).max(),
            abs(f["spread"] - g["spread"]))
    add("Z3", "exact_lk (omega = 0) vs tasep2_exact, N = 4, static + Floquet tau = 30", "1e-10",
        f"max diff {d:.1e}", pf(d < 1e-10), "exact")
    o = E.static(4, 0.0, 0.3, 0.6, alpha=0.0, delta=0.0, gamma=0.0)
    d = max(np.abs(o["rho1"] - 0.25).max(), np.abs(o["rho2"] - 0.25).max())
    add("Z4", "hops off: Langmuir isotherm rho1 = rho2 = 1/4", "1e-12", f"max diff {d:.1e}", pf(d < 1e-12), "exact")


# ----------------------------------------------------------------------------- KMC tests
def zlist(ra, rb, qs=("J1", "n1", "spread", "A")):
    out = []
    for a, b in zip(ra, rb):
        for q in qs:
            if np.isfinite(a[q][0]) and np.isfinite(b[q][0]) and (a[q][1] > 0 or b[q][1] > 0):
                out.append(z(a[q], b[q]))
    return np.array(out)


def kmc_tests(R):
    st, sd = R["static"], R["small_driven"]
    # Z5 LK N = 4 vs exact (Omega/N = 0.25)
    ex = E.static(4, A.B0, 0.125, 0.25)
    o = st.get("LK_N4static")
    fl = E.floquet(4, A.B0, A.DB, 30.0, 0.125, 0.25)
    d = sd.get("LK_N4tau30")
    if o and d:
        zj, zn = z(o["J1"], (ex["J1"], 0)), z(o["n1"], (ex["n1"], 0))
        c2 = np.mean(((d["n1_phase"] - fl["n1"]) / d["n1_phase_err"]) ** 2)
        ok = abs(zj) < 3 and abs(zn) < 3 and c2 < 2
        add("Z5", "tasep2_lk vs exact_lk N = 4, omegaD = 0.25: static J1, n1 (z); driven tau = 30 n1(t_i) chi2/dof",
            "|z| < 3; chi2/dof < 2", f"z = {zj:.2f}, {zn:.2f}; chi2/dof = {c2:.2f}", pf(ok), "xcheck")
    else:
        add("Z5", "tasep2_lk vs exact N = 4", "3 sigma", "runs missing", "not tested", "xcheck")
    # Z6 LK Omega = 0 vs B0
    zz = zlist(R.get("LK_O0.0", []), R["B0"], ("spread", "A", "J1"))
    if zz.size:
        add("Z6", "tasep2_lk (Omega = 0) vs tasep2 (B0), N = 50, 8 tau/N: spread, A, J1", "all |z| < 3",
            f"max |z| = {np.abs(zz).max():.2f} ({zz.size} values)", pf(np.abs(zz).max() < 3), "xcheck")
    # Z7 naive N = 6 tau = 30 vs exact Floquet
    g = E.exact2().floquet(6, A.B0, A.DB, 30.0)
    c2s = [np.mean(((sd[k]["n1_phase"] - g["n1"]) / sd[k]["n1_phase_err"]) ** 2) for k in sd if k.startswith("NV_N6")]
    if c2s:
        add("Z7", "naive driven N = 6, tau = 30: n1(t_i) vs exact Floquet", "chi2/dof < 2 (each seed)",
            ", ".join(f"{c:.2f}" for c in c2s), pf(max(c2s) < 2), "exact")
    # Z8 alt static N = 6 vs exact
    ex6 = E.static(6, A.B0)
    ra = [st[k]["J1"] for k in st if k.startswith("RA_N6")]
    if ra:
        m = A.combine(ra)
        zz8 = z(m, (ex6["J1"], 0))
        add("Z8", "alt RNG static N = 6 J1 vs exact", "|z| < 3", f"{m[0]:.5f} ± {m[1]:.5f} vs {ex6['J1']:.5f} (z = {zz8:.2f})",
            pf(abs(zz8) < 3), "exact")
    # Z9, Z10
    for tid, fam, what in (("Z9", "RA", "H24 xoshiro vs MT"), ("Z10", "NV", "H25a naive vs BKL")):
        zz = zlist(R[fam], R["B0"])
        if zz.size:
            mz, c2 = zz.mean(), np.mean(zz ** 2)
            ok = abs(mz) < 0.35 and c2 < 1.6
            add(tid, f"{what}, N = 50, 8 tau/N, (J1, n1, spread, A)", "|mean z| < 0.35; chi2/dof < 1.6",
                f"mean z = {mz:.2f}; chi2/dof = {c2:.2f} ({zz.size} dof)", pf(ok), "xcheck")
    # Z11 cost
    if R["NV"] and R["B0"]:
        ratio = np.array([a["cpu"][0] / b["cpu"][0] for a, b in zip(R["NV"], R["B0"])])
        rej = np.mean([a["rej_frac"][0] for a in R["NV"]])
        add("Z11", "H25b CPU ratio naive/BKL and rejection fraction", "report (3-8; ≈ 0.8)",
            f"ratio {ratio.mean():.1f} (range {ratio.min():.1f}-{ratio.max():.1f}); rejected {rej:.2f}", "report", "report")
    # Z12 onset
    on = R.get("B0_onset", (np.nan, np.nan))
    add("Z12", "B0 abs0.005 onset (N = 50, 8-point grid) vs stage 18 abs0.005", f"{REF_ABS_N50} ± 1.0 (coarse grid)",
        f"{on[0]:.2f} ± {on[1]:.2f}", pf(abs(on[0] - REF_ABS_N50) < 1.0) if np.isfinite(on[0]) else "FAIL", "xcheck")
    # Z13, Z20 symmetry
    for tid, keys, what in (("Z13", [f"LK_O{o}" for o in A.OMEGAS], "LK"), ("Z20", [f"MT_d{d}" for d in A.DELTAS_DRV], "delta < 1")):
        zs = np.array([r["dn"][0] / r["dn"][1] for k in keys for r in R.get(k, []) if r["dn"][1] > 0])
        if zs.size:
            nbad = int((np.abs(zs) >= 3).sum())
            add(tid, f"{what}: <n1 - n2> = 0 (CP symmetry), all Omega/delta and tau", "all |z| < 3",
                f"max |z| = {np.abs(zs).max():.2f}; {nbad}/{zs.size} beyond 3", pf(nbad == 0), "symmetry")
    # Z14 A(Omega) monotonic
    txt = []
    for x in (10, 15, 30):
        a = [next((r["A"][0] for r in R.get(f"LK_O{o}", []) if r["tauN"] == x), np.nan) for o in A.OMEGAS]
        txt.append(f"tau/N {x}: " + "/".join(f"{v:.4f}" for v in a) + (" mono" if np.all(np.diff(a) <= 0) else " NOT mono"))
    add("Z14", "H27a one-lobe area A/N^2 vs Omega = 0/0.1/0.3/1", "report (decreasing)", "; ".join(txt), "report", "report")
    # Z15 onset ratio
    on0 = R.get("LK_O0.0_onset", (np.nan,))[0]
    txt = [f"Omega {o}: {R.get(f'LK_O{o}_onset', (np.nan, np.nan))[0]:.2f} ± {R.get(f'LK_O{o}_onset', (np.nan, np.nan))[1]:.2f}"
           f" (ratio {R.get(f'LK_O{o}_onset', (np.nan,))[0] / on0:.2f}, pred {V_SHOCK / (V_SHOCK + o):.2f})" for o in A.OMEGAS]
    add("Z15", "H27b onset tau_c(Omega)/tau_c(0) vs v/(v + Omega); nan = A/N^2 never reaches 0.005", "report", "; ".join(txt),
        "report", "report")
    # Z16 static profiles
    txt = []
    for o in A.OMEGAS:
        p = st.get(f"LK_O{o}_static")
        if p:
            rt = p["rho1"] + p["rho2"]
            grad = np.abs(np.diff(rt))
            txt.append(f"Omega {o}: rho_tot(mid) {rt[len(rt) // 2]:.3f}, max gradient {grad.max():.3f} at i = {grad.argmax() + 1}")
    add("Z16", "H27c static total profile: bulk density and wall position", "report", "; ".join(txt), "report", "report")
    # Z17 delta exact N = 6
    txt, ok = [], True
    for d in A.DELTAS_N6:
        runs = [st[k]["J1"] for k in st if k.startswith(f"MT_N6static_d{d}_")]
        if runs:
            m = A.combine(runs)
            e6 = E.static(6, A.B0, delta=d)["J1"]
            zz17 = z(m, (e6, 0))
            ok &= abs(zz17) < 3
            txt.append(f"delta {d}: {m[0]:.5f} ± {m[1]:.5f} vs {e6:.5f} (z = {zz17:.2f})")
    if txt:
        add("Z17", "static J1 KMC N = 6 vs exact at delta = 0.1, 0.5", "|z| < 3", "; ".join(txt), pf(ok), "exact")
    # Z18 J(delta)
    ex4 = [E.static(4, A.B0, delta=d)["J1"] for d in A.DELTAS_ST]
    ex6 = [E.static(6, A.B0, delta=d)["J1"] for d in A.DELTAS_ST]
    k50 = [A.combine([st[k]["J1"] for k in st if k.startswith(f"MT_N50static_d{d}_")]) for d in A.DELTAS_ST]
    mono = all(np.all(np.diff(v) > 0) for v in (ex4, ex6, [m[0] for m in k50]))
    jam = "; ".join(f"d {d}: J1/(d/4) = {m[0] / (d / 4):.3f}" for d, m in zip(A.DELTAS_ST, k50))
    add("Z18", "H30a J1(delta) increasing (exact N = 4, 6; KMC N = 50) and jam check J1 = delta/4", "report",
        f"monotonic: {mono}; {jam}", "report", "report")
    # Z19 onset vs delta
    txt = [f"delta {d}: {R.get(f'MT_d{d}_onset', (np.nan, np.nan))[0]:.2f} ± {R.get(f'MT_d{d}_onset', (np.nan, np.nan))[1]:.2f}"
           for d in (*A.DELTAS_DRV, 1.0)]
    add("Z19", "H30b onset vs delta (nan = A/N^2 never reaches 0.005, e.g. jammed)", "report", "; ".join(txt), "report", "report")


def write_report():
    os.makedirs(A.DATA, exist_ok=True)
    npass = sum(r[4] == "pass" for r in ROWS)
    nfail = sum(r[4] == "FAIL" for r in ROWS)
    nrep = sum(r[4] == "report" for r in ROWS)
    nnt = sum(r[4] == "not tested" for r in ROWS)
    with open(os.path.join(A.DATA, "test_report_appendix.md"), "w", encoding="utf-8", newline="\n") as f:
        f.write(f"# Stage 22 test report (test_appendix.py 1.0)\n\n{npass} pass / {nfail} FAIL / {nrep} report / {nnt} not tested\n\n"
                "| ID | test | expected | measured ± error | verdict | type |\n|---|---|---|---|---|---|\n")
        for r in ROWS:
            f.write("| " + " | ".join(str(x) for x in r) + " |\n")
    print(f"{npass} pass / {nfail} FAIL / {nrep} report / {nnt} not tested")


if __name__ == "__main__":
    z1_z2()
    z3_z4()
    if not (len(sys.argv) > 1 and sys.argv[1] == "core"):
        with open(os.path.join(A.DATA, "results_appendix.pkl"), "rb") as fh:
            kmc_tests(pickle.load(fh))
    write_report()
