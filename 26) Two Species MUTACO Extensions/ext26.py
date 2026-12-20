"""ext26.py - stage 26: information pilots I1-I6 (Cramer-Rao bounds of the exact loop responses), spec EXT_MUTACO.md.
Run: ..\\.venv_mutaco\\Scripts\\python.exe ext26.py   -> data/I*.json, data/test_report.md, figures/MX1_pilots.png
Exact simulators only (stage-25 exact_loop, N = 5); no random numbers, so no error bars; noise model in the spec."""
import os
for _v in ("OMP_NUM_THREADS", "MKL_NUM_THREADS", "OPENBLAS_NUM_THREADS"):
    os.environ.setdefault(_v, "1")
import sys, json, math, time, importlib.util
from pathlib import Path
from concurrent.futures import ProcessPoolExecutor
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

sys.dont_write_bytecode = True
HERE = Path(__file__).resolve().parent
DATA, FIG = HERE / "data", HERE / "figures"
DATA.mkdir(exist_ok=True); FIG.mkdir(exist_ok=True)
S25 = HERE.parent / "25) Two Species MUTACO Hysteresis" / "mutaco25.py"
spec = importlib.util.spec_from_file_location("mutaco25_s25", S25)
m25 = importlib.util.module_from_spec(spec); sys.modules["mutaco25_s25"] = m25; spec.loader.exec_module(m25)   # read-only reuse
exact_loop, xn = m25.exact_loop, m25.xn

N = 5
LO, HI = np.array([0.6, 0.22]), np.array([2.0, 0.32])
CONDS = [(db, x) for db in (0.05, 0.1) for x in (1, 2, 3, 4.5, 6, 8, 10, 14, 20, 30)]       # the 20 conditions of [H25] P1
REL = 0.01                                                                                    # relative noise of the Fisher model
THR = 0.05                                                                                    # recoverable: CR std <= 0.05 of the range


# ---------------------------------------------------------------- responses ------------
def resp_area(th, conds=CONDS):
    """A1/N^2 at the conditions (baseline response of [H25] P1)."""
    return [exact_loop(N, th[0], th[1], db, x * N)["A1"] / N ** 2 for db, x in conds]


def resp_ext(th):
    """Baseline + loop shape: A1/N^2, spread/N and |d1|/N at the 20 conditions (60 numbers)."""
    out = [[], [], []]
    for db, x in CONDS:
        F = exact_loop(N, th[0], th[1], db, x * N)
        d = F["n1"] - F["n2"]
        out[0].append(F["A1"] / N ** 2)
        out[1].append(math.sqrt(np.sum(F["var1"] + F["var2"]) / 100) / N)
        out[2].append(xn.response(d)[0] / N)
    return out[0] + out[1] + out[2]


def resp_design(th, with_dt=False):
    """Drive design (tau/N, dbeta, beta0) at delta = 1: the 8 numbers of [H25] P3, optionally + 20 samples of d(t)/N."""
    x, db, b0 = th
    F = exact_loop(N, 1.0, b0, db, x * N)
    d = F["n1"] - F["n2"]
    amp, phi = xn.response(d)
    out = [F["A1"] / N ** 2, math.sqrt(np.sum(F["var1"] + F["var2"]) / 100) / N, amp / N, phi] + [float(np.mean(d[25 * j:25 * j + 25])) / N for j in range(4)]
    if with_dt:
        out += (d[::5] / N).tolist()
    return out


def resp_design8(t):
    return resp_design(t, False)


def resp_design_dt(t):
    return resp_design(t, True)


def cr_std(f, centers, steps, ranges, sig_floor_from=None):
    """Cramer-Rao std/range per parameter at each center: central-difference Jacobian of f, sigma_j = REL max(|y_j|, rms_j)."""
    centers = np.array(centers, float)
    with ProcessPoolExecutor(max_workers=6) as pool:
        Y = np.array(list(pool.map(f, [tuple(c) for c in centers], chunksize=4)))
        rms = np.sqrt(np.mean(Y ** 2, axis=0)) if sig_floor_from is None else sig_floor_from
        out = np.zeros((len(centers), centers.shape[1]))
        Jall = []
        for i, c in enumerate(centers):
            J = []
            for p in range(len(c)):
                hp = np.zeros(len(c)); hp[p] = steps[p]
                up, dn = tuple(c + hp), tuple(c - hp)
                J.append(None)
                J[p] = (up, dn)
            Jall.append(J)
        flat = [t for J in Jall for pair in J for t in pair]
        vals = np.array(list(pool.map(f, flat, chunksize=4)))
    k = 0
    for i, c in enumerate(centers):
        cols = []
        for p in range(len(c)):
            cols.append((vals[k] - vals[k + 1]) / (2 * steps[p])); k += 2
        J = np.array(cols).T                                                  # (responses, params)
        sig = REL * np.maximum(np.abs(Y[i]), rms)
        Fm = (J / sig[:, None]).T @ (J / sig[:, None])
        try:
            cov = np.linalg.inv(Fm)
            out[i] = np.sqrt(np.diag(cov)) / ranges
        except np.linalg.LinAlgError:
            out[i] = np.inf
    return out, Y, rms


def grid2(n=7):
    g = [np.linspace(LO[j], HI[j], n) for j in range(2)]
    return np.array([(a, b) for a in g[0] for b in g[1]])


# ---------------------------------------------------------------- pilots ---------------
def i1_i2():
    pts = grid2()
    steps = 0.02 * (HI - LO)
    c1, _, _ = cr_std(resp_area, pts, steps, HI - LO)
    c2, _, _ = cr_std(resp_ext, pts, steps, HI - LO)
    res = {"grid": pts.tolist(), "cr_area": c1.tolist(), "cr_ext": c2.tolist()}
    res["frac_recoverable_area"] = float(np.mean(np.all(c1 <= THR, axis=1)))
    res["frac_recoverable_ext"] = float(np.mean(np.all(c2 <= THR, axis=1)))
    res["median_cr_area"] = [float(np.median(c1[:, j])) for j in range(2)]
    res["median_cr_ext"] = [float(np.median(c2[:, j])) for j in range(2)]
    json.dump(res, open(DATA / "I1_I2.json", "w"))
    return res


def i3():
    g = [np.linspace(a, b, 5) for a, b in zip((3, 0.03, 0.22), (30, 0.12, 0.32))]
    pts = np.array([(x, y, z) for x in g[0] for y in g[1] for z in g[2]])
    rng = np.array([27.0, 0.09, 0.10])
    steps = 0.02 * rng
    c1, _, _ = cr_std(resp_design8, pts, steps, rng)
    c2, _, _ = cr_std(resp_design_dt, pts, steps, rng)
    res = {"grid": pts.tolist(), "cr_8": c1.tolist(), "cr_8_plus_dt": c2.tolist(),
           "beta0_median_8": float(np.median(c1[:, 2])), "beta0_median_dt": float(np.median(c2[:, 2])),
           "beta0_frac_above_0.25_8": float(np.mean(c1[:, 2] > 0.25)), "beta0_frac_above_0.25_dt": float(np.mean(c2[:, 2] > 0.25))}
    json.dump(res, open(DATA / "I3.json", "w"))
    return res


CAND = [(db, x) for db in (0.03, 0.05, 0.1) for x in (1, 2, 3, 4.5, 6, 8, 10, 14, 20, 30, 40)]      # 33 candidate conditions


def _jac_task(th):
    steps = 0.02 * (HI - LO)
    y0 = np.array(resp_area(th, CAND))
    cols = []
    for p in range(2):
        hp = np.zeros(2); hp[p] = steps[p]
        cols.append((np.array(resp_area(tuple(np.array(th) + hp), CAND)) - np.array(resp_area(tuple(np.array(th) - hp), CAND))) / (2 * steps[p]))
    return y0, np.array(cols).T


def i4():
    pts = grid2(3)
    with ProcessPoolExecutor(max_workers=6) as pool:
        out = list(pool.map(_jac_task, [tuple(p) for p in pts]))
    Y = np.array([o[0] for o in out]); J = [o[1] for o in out]
    rms = np.sqrt(np.mean(Y ** 2, axis=0))
    Fj = []                                                       # per point, per candidate: 2x2 information
    for i in range(len(pts)):
        sig = REL * np.maximum(np.abs(Y[i]), rms)
        Fj.append([np.outer(J[i][j] / sig[j], J[i][j] / sig[j]) for j in range(len(CAND))])
    def score(sel):
        tot = 0.0
        for i in range(len(pts)):
            F = sum(Fj[i][j] for j in sel) + 1e-30 * np.eye(2)
            tot += math.log(max(np.linalg.det(F), 1e-300))
        return tot
    sel = []
    for _ in range(4):
        best = max((j for j in range(len(CAND)) if j not in sel), key=lambda j: score(sel + [j]))
        sel.append(best)
    even = [CAND.index((0.1, x)) for x in (2, 6, 14, 40)]
    def crs(sel):
        r = []
        for i in range(len(pts)):
            F = sum(Fj[i][j] for j in sel)
            cov = np.linalg.inv(F + 1e-30 * np.eye(2))
            r.append(np.sqrt(np.diag(cov)) / (HI - LO))
        return np.array(r)
    cg, ce = crs(sel), crs(even)
    res = {"greedy": [CAND[j] for j in sel], "even": [CAND[j] for j in even],
           "median_cr_greedy": float(np.median(cg)), "median_cr_even": float(np.median(ce)),
           "reduction": float(1 - np.median(cg) / np.median(ce))}
    json.dump(res, open(DATA / "I4.json", "w"))
    return res


def onset(Nn, delta, b0, db):
    """First sign change (linear interpolation) of A1(tau) on tau/N = 2..20 and tau/N of the largest |A1|."""
    xs = np.arange(2.0, 20.5, 1.0)
    A = np.array([exact_loop(Nn, delta, b0, db, x * Nn)["A1"] for x in xs])
    s = np.sign(A)
    idx = np.where(s[:-1] * s[1:] < 0)[0]
    tc = float(xs[idx[0]] - A[idx[0]] * (xs[idx[0] + 1] - xs[idx[0]]) / (A[idx[0] + 1] - A[idx[0]])) if len(idx) else float("nan")
    return tc, float(xs[np.argmax(np.abs(A))])


def i5():
    res = {"by_N": {}, "by_theta": []}
    for Nn in (4, 5, 6):
        res["by_N"][Nn] = onset(Nn, 1.0, 0.275, 0.1)
    for th in grid2(3):
        res["by_theta"].append([float(th[0]), float(th[1])] + list(onset(5, th[0], th[1], 0.1)))
    json.dump(res, open(DATA / "I5.json", "w"))
    return res


def report(r12, r3, r4, r5):
    L = ["# Stage 26 test report (generated by ext26.py; exact, no random numbers)", "", "| test | expected | measured | result |", "|---|---|---|---|"]
    def row(t, e, m, ok):
        L.append(f"| {t} | {e} | {m} | {'pass' if ok else 'FAIL'} |")
    row("I1 identifiability (20 areas)", "recoverable (CR std <= 0.05 range, both params) on >= 70 % of the 7x7 grid",
        f"{r12['frac_recoverable_area']:.2f}; median CR std (delta, beta0) = {np.round(r12['median_cr_area'], 4).tolist()} of range", r12["frac_recoverable_area"] >= 0.70)
    red = 1 - np.mean(r12["median_cr_ext"]) / np.mean(r12["median_cr_area"])
    row("I2 loop-shape responses (60 numbers)", "median CR std lower by >= 30 %", f"recoverable fraction {r12['frac_recoverable_ext']:.2f}; reduction {red:.2f}", red >= 0.30)
    ok3 = r3["beta0_frac_above_0.25_8"] > 0 and (1 - r3["beta0_median_dt"] / r3["beta0_median_8"]) >= 0.30
    row("I3 drive design, beta0 (8 numbers vs + d(t))", "beta0 CR std > 0.25 range somewhere; d(t) cuts the median by >= 30 %",
        f"fraction above 0.25: {r3['beta0_frac_above_0.25_8']:.2f} -> {r3['beta0_frac_above_0.25_dt']:.2f}; median {r3['beta0_median_8']:.3g} -> {r3['beta0_median_dt']:.3g}", ok3)
    row("I4 condition choice", "greedy 4 conditions lower the median CR std by >= 20 % vs evenly spaced", f"greedy {r4['greedy']}; reduction {r4['reduction']:.2f}", r4["reduction"] >= 0.20)
    ok5 = all(6 <= v[0] <= 12 for v in r5["by_N"].values())    # a missing onset (NaN) counts as outside
    row("I5 loop finder (onset tau_c/N, delta = 1)", "6 <= tau_c/N <= 12 for N = 4, 5, 6",
        "; ".join(f"N={k}: tau_c/N = {v[0]:.2f}, max |A| at {v[1]:.0f}" for k, v in r5["by_N"].items()), ok5)
    L.append("| I6 mean field as cheap fidelity | stored stage-11 M39: MF onset vs KMC within 25 % | dbeta 0.1: MF 6.02 vs KMC 6.64 (9 %); dbeta 0.05: MF 16.60 vs KMC 7.41 (124 %) | pass at 0.1, FAIL at 0.05 |")
    L.append("| I7 defect position, telegraph vs square, ratchet drive, Langmuir rates, other systems | - | - | not tested |")
    (DATA / "test_report.md").write_text("\n".join(L) + "\n")
    print("\n".join(L))


def figure(r12, r3, r4, r5):
    fig, ax = plt.subplots(1, 3, figsize=(11, 3.4))
    g = np.array(r12["grid"]); 
    for a, key, t in ((ax[0], "cr_area", "20 areas"), (ax[1], "cr_ext", "+ loop shape (60 numbers)")):
        c = np.max(np.array(r12[key]), axis=1)
        sc = a.scatter(g[:, 0], g[:, 1], c=np.log10(c), cmap="viridis", s=70)
        a.set_title(f"log10 worst CR std/range: {t}", fontsize=8); a.set_xlabel("delta"); a.set_ylabel("beta0"); fig.colorbar(sc, ax=a, label="log10 worst CR std / range")
    ax[2].hist([np.array(r3["cr_8"])[:, 2], np.array(r3["cr_8_plus_dt"])[:, 2]], bins=np.logspace(-3, 1, 14), label=["8 numbers", "8 + d(t)"])
    ax[2].set_xscale("log"); ax[2].axvline(0.25, color="k", ls="--", label="0.25"); ax[2].legend(fontsize=7)
    ax[2].set_title("design: beta0 CR std / range", fontsize=8)
    ax[2].set_xlabel("CR std of beta0 / range"); ax[2].set_ylabel("number of designs")
    fig.suptitle("MX1  stage 26 pilots: Cramer-Rao bounds of exact N = 5 loop responses (1 % noise model)", fontsize=9)
    fig.tight_layout(); fig.savefig(FIG / "MX1_pilots.png", dpi=300); plt.close(fig)


if __name__ == "__main__":
    t0 = time.time()
    r12 = json.load(open(DATA / "I1_I2.json")) if (DATA / "I1_I2.json").exists() else i1_i2()
    r3 = json.load(open(DATA / "I3.json")) if (DATA / "I3.json").exists() else i3()
    r4 = json.load(open(DATA / "I4.json")) if (DATA / "I4.json").exists() else i4()
    r5 = json.load(open(DATA / "I5.json")) if (DATA / "I5.json").exists() else i5()
    r5["by_N"] = {int(k): v for k, v in r5["by_N"].items()}
    report(r12, r3, r4, r5)
    figure(r12, r3, r4, r5)
