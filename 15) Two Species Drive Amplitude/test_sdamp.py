"""test_sdamp.py - stage 15 part 1 tests A1-A7 (spec AMPLITUDE_2SPECIES.md section 5) -> data/test_report_sdamp.md.
Run: py -3.12 test_sdamp.py   (re-analyses the AM runs, about 1 minute)"""
import os
for _v in ("OMP_NUM_THREADS", "MKL_NUM_THREADS", "OPENBLAS_NUM_THREADS"):
    os.environ.setdefault(_v, "1")
import numpy as np
from scipy.optimize import curve_fit
import sdamp as s

rows = {(r["db"], r["tau"]): r for r in s.analyse()}
rob = {}
def robust(db, tau, dt):
    if (db, tau) not in rob:
        rob[(db, tau)] = s.point_robust(db, tau, dt)
    return rob[(db, tau)]
DT = {p[:2]: p[2] for p in s.POINTS}
res = []                                  # (id, test, expected, measured, verdict)
def sig(a, ea, b, eb):
    return abs(a - b) / np.hypot(ea, eb)
def add(i, t, e, m, v):
    res.append((i, t, e, m, v))

# A1: stage-13 values (window fit)
for db, tau, ref, eref in ((0.1, 4000, 0.298, 0.001), (0.05, 8000, 0.143, 0.001)):
    r = rows[(db, tau)]
    z = sig(r["speed"], r["err"], ref, eref)
    add("A1", f"window-fit speed, dbeta={db}", f"{ref} +- {eref} (stage 13)", f"{r['speed']:.4f} +- {r['err']:.4f} ({z:.1f} sigma)", "passed" if z < 3 else "failed")
# A2: even vs odd half-periods, every point
bad = []
for (db, tau), r in rows.items():
    z = sig(r["v_even"], r["e_even"], r["v_odd"], r["e_odd"])
    if z >= 3:
        bad.append(f"db={db} tau={tau} ({z:.1f} sigma)")
add("A2", "even vs odd half-period speed, all 14 points", "agree within 3 sigma", f"{len(rows) - len(bad)} of {len(rows)} agree" + (": fail at " + "; ".join(bad) if bad else ""), "passed" if not bad else "failed")
# A3: tau independence (window fit and robust fit)
def pair(db, ta, tb, kind):
    if kind == "win":
        a, b = rows[(db, ta)], rows[(db, tb)]
        return sig(a["speed"], a["err"], b["speed"], b["err"]), a["speed"], b["speed"]
    a, b = robust(db, ta, DT[(db, ta)]), robust(db, tb, DT[(db, tb)])
    return sig(a["v_up"], a["e_up"], b["v_up"], b["e_up"]), a["v_up"], b["v_up"]
for db, ta, tb, kind in ((0.02, 20000, 30000, "win"), (0.15, 2700, 5400, "win"), (0.15, 5400, 10800, "win"),
                         (0.25, 1600, 3200, "win"), (0.25, 3200, 6400, "win"), (0.25, 6400, 12800, "win"),
                         (0.15, 5400, 10800, "robust"), (0.25, 3200, 6400, "robust"), (0.25, 6400, 12800, "robust")):
    z, a, b = pair(db, ta, tb, kind)
    add("A3", f"tau independence ({kind} fit), dbeta={db}, tau {ta} vs {tb}", "within 3 sigma", f"{a:.4f} vs {b:.4f} ({z:.1f} sigma)", "passed" if z < 3 else "failed")
# A4: MF
for db, tau, mf in ((0.1, 4000, 0.2833), (0.05, 8000, 0.1321)):
    r = rows[(db, tau)]
    add("A4", f"window fit vs mean-field front, dbeta={db}", f"MF {mf}", f"{r['speed']:.4f} +- {r['err']:.4f} (ratio {r['speed'] / mf:.3f})", "report")
# A5: fit over dbeta <= 0.1 (window)
sel = [r for (db, tau), r in rows.items() if db <= 0.1 and tau != 30000]
d = np.array([r["db"] for r in sel]); v = np.array([r["speed"] for r in sel]); e = np.array([r["err"] for r in sel])
f = lambda x, c, p: c * x ** p
po, pc = curve_fit(f, d, v, p0=[3, 1], sigma=e, absolute_sigma=True)
chi = float((((f(d, *po) - v) / e) ** 2).sum()) / (len(d) - 2)
add("A5", "v = c dbeta^p, dbeta <= 0.1 (window fit)", "p = 1 would be linear", f"c = {po[0]:.2f} +- {np.sqrt(pc[0, 0]):.2f}, p = {po[1]:.3f} +- {np.sqrt(pc[1, 1]):.3f}, chi2/dof {chi:.1f}", "report")
# A6: DWT ratio
for (db, tau), r in rows.items():
    if tau in (20000, 8000, 4000, 5400, 6400) and "V_dwt" in r:
        add("A6", f"V_dwt / v (window), dbeta={db}, tau={tau}", "report", f"{r['V_dwt'] / r['speed']:.3f}", "report")
# A7: saturation (robust rising branch at dbeta >= 0.15 vs beta0)
for db, tau in ((0.15, 5400), (0.25, 6400)):
    a = robust(db, tau, DT[(db, tau)])
    add("A7", f"robust rising-branch speed vs beta0 = 0.275, dbeta={db}", "report (hypothesis v -> beta0)", f"{a['v_up']:.4f} +- {a['e_up']:.4f}", "report")

npass = sum(x[4] == "passed" for x in res); nfail = sum(x[4] == "failed" for x in res); nrep = sum(x[4] == "report" for x in res)
with open(os.path.join(s.HERE, "data", "test_report_sdamp.md"), "w", encoding="utf8") as fh:
    fh.write(f"# Stage 15 part 1 test report (test_sdamp.py): {npass} passed, {nfail} failed, {nrep} report\n\n| id | test | expected | measured | verdict |\n|---|---|---|---|---|\n")
    for x in res:
        fh.write("| " + " | ".join(x) + " |\n")
print(f"{npass} passed, {nfail} failed, {nrep} report")
for x in res:
    if x[4] == "failed":
        print("FAILED:", x[1], x[3])
