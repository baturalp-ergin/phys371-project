"""test_protA.py - stage 15 part 2, step 1: tests P1-P5 (spec DRIVEPROT_A_2SPECIES.md section C)
-> data/test_report_protA.md.  Run: py -3.12 test_protA.py [workers]"""
import os
for _v in ("OMP_NUM_THREADS", "MKL_NUM_THREADS", "OPENBLAS_NUM_THREADS"):
    os.environ.setdefault(_v, "1")
import glob
import math
import sys
import numpy as np
import protA as P

W = int(sys.argv[1]) if len(sys.argv) > 1 else 4
SUB = "P"
res = []
def add(i, t, e, m, v):
    res.append((i, t, e, m, v)); print(i, v, "-", m[:120], flush=True)
def zsig(a, ea, b, eb):
    return abs(a - b) / math.hypot(ea, eb)

# ---- P1: copy blocks
add("P1", "BEGIN/END COPY byte identity", "exact", "no copy blocks are used in protA.py: stage 8/9/13 code is imported read-only by path", "not tested")

# ---- P2: N = 200, dbeta = 0.1, tau = 2000 vs stage-9 DR1
warm, per = P.lengths(200, 2000)
runs = [(f"P2_N200_db0.1_tau2000_s{k}", P.args_drive(200, P.B0, 0.1, 2000, P.SEED_BASE["P"] + 10 + k, P.INITS[k], warm, per)) for k in range(4)]
P.execute(runs, SUB, W)
new = P.pool_runs([os.path.join(P.DATA, SUB, n + ".csv") for n, _ in runs], 200)
old_files = sorted(glob.glob(os.path.join(P.drv.DATA, "DR1_N200_db0.1_tau2000_s*.csv")))
old = P.pool_runs(old_files, 200)
for q, nm in (("spread", "spread"), ("A", "one-lobe area |A|")):
    z = zsig(new[q], new[q + "_err"], old[q], old[q + "_err"])
    add("P2", f"{nm}, N=200 dbeta=0.1 tau=2000 (new {len(runs)} seeds vs stage-9 DR1 {len(old_files)} seeds)", "agree within 3 sigma",
        f"{new[q]:.4f} +- {new[q + '_err']:.4f} vs {old[q]:.4f} +- {old[q + '_err']:.4f} ({z:.1f} sigma)", "passed" if z < 3 else "failed")

# ---- P3: schedule vs --drive bit identity (N = 20)
a = P.args_drive(20, P.B0, 0.1, 100, 4242, "empty", 5, 40, 10)
b = P.args_schedule(20, 100, P.drv.square_pieces(0.1, 100), 4242, "empty", 5, 40, 10)
pa, pb = os.path.join(P.DATA, SUB, "P3_drive.csv"), os.path.join(P.DATA, SUB, "P3_schedule.csv")
P.cr.run_file(a, pa); P.cr.run_file(b, pb)
oa, ob = P.read(pa), P.read(pb)
same = all(oa[s][1] == ob[s][1] for s in ("phase", "phase_summary", "blocks") if s in oa and s in ob)
sec = [s for s in ("phase", "phase_summary", "blocks") if s in oa]
add("P3", "square wave: --drive vs --schedule (2 pieces), same seed, N = 20", "bit-identical sections " + ", ".join(sec), "identical" if same else "DIFFERENT", "passed" if same else "failed")

# ---- P4: N = 6 sine drive (M = 20 pieces) vs exact Floquet of the same schedule
tau, M, amp = 60.0, 20, 0.1
pieces = P.sine_pieces(P.B0, amp, tau, M)
args = P.args_schedule(6, tau, pieces, P.SEED_BASE["P"] + 40, "empty", 200, 200000, 20)
p4 = os.path.join(P.DATA, SUB, "P4_N6_sine.csv")
P.execute([("P4_N6_sine", args)], SUB, 1)
o = P.read(p4)
ph = P.drv.phase(o)
tj = tau * np.arange(100) / 100
fq = P.cr.floquet_alpha(6, [(d, b1, b2, 1.0, 1.0) for d, b1, b2 in pieces], tj)
e1, e2 = P.cr.mean_numbers(fq["P_t"], 6)
z = np.concatenate([(ph["n1"] - e1) / ph["n1_err"], (ph["n2"] - e2) / ph["n2_err"]])
chi = float((z ** 2).sum()) / len(z)
add("P4", "N = 6 sine drive, tau = 60, amp 0.1, M = 20: stroboscopic <n1>,<n2> vs exact Floquet", "chi2/dof <= 2",
    f"chi2/dof {chi:.2f} over {len(z)} values, max |z| {np.abs(z).max():.1f}", "passed" if chi <= 2 else "failed")

# ---- P5: convergence in M (N = 100, amp 0.1, tau = 1000, tau/N = 10)
tau5, amp5 = 1000, 0.1
warm, per = P.lengths(100, tau5)
runs5 = []
for M in (10, 20, 40, 80):
    for k in range(4):
        runs5.append((f"P5_M{M}_s{k}", P.args_schedule(100, tau5, P.sine_pieces(P.B0, amp5, tau5, M), P.SEED_BASE["P"] + 50 + k, P.INITS[k], warm, per)))
P.execute(runs5, SUB, W)
H = {}
for M in (10, 20, 40, 80):
    hs = np.array([P.harmonics(P.one_run(P.read(os.path.join(P.DATA, SUB, f"P5_M{M}_s{k}.csv")), 100)["d"]) for k in range(4)])
    H[M] = (hs.mean(0), hs.std(0, ddof=1) / 2)
for k, nm in ((0, "A1"), (2, "A3")):
    a40, e40 = H[40][0][k], H[40][1][k]; a80, e80 = H[80][0][k], H[80][1][k]
    rel = abs(a40 - a80) / a80
    add("P5", f"{nm}(M=40) vs {nm}(M=80), same seeds, N=100 tau=1000 amp 0.1", "change < 2 %",
        f"{a40:.3f} vs {a80:.3f} (change {100 * rel:.1f} %; seed errors {e40:.3f}, {e80:.3f}); M=10: {H[10][0][k]:.3f}, M=20: {H[20][0][k]:.3f}", "passed" if rel < 0.02 else "failed")
even = [H[80][0][1], H[80][0][3]]
add("P5b", "even harmonics A2, A4 at M = 80 (half-wave symmetry; spec P7 preview)", "~ 0 within 3 sigma",
    f"A2 {even[0]:.3f} +- {H[80][1][1]:.3f}, A4 {even[1]:.3f} +- {H[80][1][3]:.3f} (A1 = {H[80][0][0]:.2f})", "report")


# ---- P6/P7: half-wave symmetry and even harmonics (SP3), P11/P13: FDT linearity and plateau (SP5); only if the families exist
import csv
f3 = os.path.join(P.DATA, "SP3_summary.csv")
if os.path.exists(f3):
    r3 = [{k: (float(v) if k != "kind" else v) for k, v in r.items()} for r in csv.DictReader(l for l in open(f3) if not l.startswith("#"))]
    c2 = np.array([r["halfwave_chi2dof"] for r in r3])
    add("P6", "half-wave symmetry d(t) + d(t+tau/2) = 2 mean(d), all SP3 points (sine and square)", "chi2/dof ~ 1 (pooled <= 2)",
        f"pooled mean chi2/dof {c2.mean():.2f}; {int((c2 <= 2).sum())} of {len(c2)} points <= 2; max {c2.max():.1f}", "passed" if c2.mean() <= 2 else "failed")
    ratio = [(r["H2"] / r["H1"]) for r in r3 if r["H1"] > 5]
    sig = [max(r["H2"] / r["H2_err"], r["H4"] / r["H4_err"]) for r in r3 if r["H1"] > 5 and r["H2_err"] > 0 and r["H4_err"] > 0]
    add("P7", "even harmonics A2, A4 (noise-corrected) against seed errors, points with A1 > 5", "A2, A4 ~ 0 within errors",
        f"median A2/A1 {np.median(ratio):.3f}, max A2/A1 {max(ratio):.3f}; {int(np.sum(np.array(sig) <= 3))} of {len(sig)} points within 3 sigma", "report")
f5 = os.path.join(P.DATA, "SP5_fdt.csv")
if os.path.exists(f5):
    r5 = [{k: float(v) for k, v in r.items()} for r in csv.DictReader(l for l in open(f5) if not l.startswith("#"))]
    zs = []
    for r in r5:
        for part in ("re", "im"):
            a, b = r[f"{part}_chi_h0.01"], r[f"{part}_chi_h0.02"]
            zs.append(abs(a - b) / math.hypot(r[f"err_{part}_h0.01"], r[f"err_{part}_h0.02"]))
    zs = np.array(zs)
    add("P11", "chi(omega) at h0 = 0.01 vs 0.02 (Re and Im, 10 frequencies)", "agree within 3 sigma",
        f"{int((zs < 3).sum())} of {len(zs)} agree; max {zs.max():.1f} sigma", "passed" if (zs < 3).all() else "failed")
    T = np.array([r["Teff_h0.01"] for r in r5]); eT = np.array([r["Teff_err_h0.01"] for r in r5])
    top = slice(-3, None); w = 1 / eT[top] ** 2; Tm = (T[top] * w).sum() / w.sum(); chi = float((((T[top] - Tm) / eT[top]) ** 2).sum()) / 2
    add("P13", "high-frequency plateau of T_eff (top three omega, h0 = 0.01)", "report", f"T_eff(omega = {r5[-3]['omega']:.3f}, {r5[-2]['omega']:.3f}, {r5[-1]['omega']:.3f}) = {T[-3]:.3g}, {T[-2]:.3g}, {T[-1]:.3g}; constant-fit chi2/dof {chi:.2f} -> plateau {'yes' if chi <= 2 else 'no'}", "report")

np_, nf, nr, nn = (sum(x[4] == k for x in res) for k in ("passed", "failed", "report", "not tested"))
with open(os.path.join(P.DATA, "test_report_protA.md"), "w", encoding="utf8") as fh:
    fh.write(f"# Stage 15 part 2 step 1 (test_protA.py): {np_} passed, {nf} failed, {nr} report, {nn} not tested\n\n| id | test | expected | measured | verdict |\n|---|---|---|---|---|\n")
    for x in res:
        fh.write("| " + " | ".join(x) + " |\n")
print(f"{np_} passed, {nf} failed, {nr} report, {nn} not tested")
