"""test_transition.py - stage 24 tests D1-D7 (TRANSITION_2SPECIES.md section 5) -> data/test_report_transition.md.
Run after `transition.py analyse` and `transition.py old`: py -3.12 test_transition.py   (about 10 s)"""
import csv
import os
import pickle

import numpy as np

import sys

import transition as T

sys.stdout.reconfigure(encoding="utf-8")

R = pickle.load(open(os.path.join(T.DATA, "results.pkl"), "rb"))
Q = pickle.load(open(os.path.join(T.DATA, "results_old.pkl"), "rb"))
out = []


def add(i, what, exp, meas, v):
    out.append((i, what, exp, meas, v))


def versus(i, what, a, ea, b, eb):
    z = abs(a - b) / np.hypot(ea, eb)
    add(i, what, f"{b:.4f} ± {eb:.4f}, 3σ", f"{a:.4f} ± {ea:.4f} ({z:.1f}σ)", "passed" if z < 3 else "failed")


if __name__ == "__main__":
    with open(os.path.join(T.CODE, "18) Two Species Error Budget", "data", "TE23_shock_estimators.csv")) as f:
        eb = [r for r in csv.DictReader(x for x in f if not x.startswith("#")) if r["N"] in ("200", "400")]
    for r in eb:
        N, db = int(r["N"]), float(r["dbeta"])
        for x, c, e in (("W", "window", "e_window"), ("R", "robust", "e_robust"), ("F", "front0.5", "e_front")):
            if np.isfinite(float(r[c])):
                versus("D1", f"{x}, N={N}, Δβ={db} vs stage 18", *T.ms(R[(N, db)][x]), float(r[c]), float(r[e]))
    versus("D2", "S, N=200, Δβ=0.1 vs stage 21", *T.ms(R[(200, 0.1)]["S"]), 0.233348, 0.00375354)
    versus("D2", "S, N=400, Δβ=0.1 vs stage 21", *T.ms(R[(400, 0.1)]["S"]), 0.243242, 0.000757034)
    s = T.analyse_arrays([T.synth(seed=k) for k in range(3)], 200, 10, 250)
    for x in ("O", "Nw"):
        v = np.nanmean(s[x])
        add("D3", f"synthetic, {x}", "0.25 within 3 %", f"{v:.4f}", "passed" if abs(v / 0.25 - 1) < 0.03 else "failed")
    add("D4", "synthetic, W (true speed of both walls 0.25)", "report; H2: above 0.25",
        f"{np.nanmean(s['W']):.4f}, majority flip in {np.nanmean(s['flipfrac']):.2f} of the fits", "report")
    z = {}
    for q, r in R.items():
        (a, ea), (b, ebb) = T.ms(r["O1"]), T.ms(r["O2"])
        z[q] = abs(a - b) / np.hypot(ea, ebb)
    w = max(z, key=z.get)
    add("D5", "O, leg 1 vs leg 2, 16 points", "all within 3σ", f"max {z[w]:.1f}σ at N={w[0]}, Δβ={w[1]}", "passed" if z[w] < 3 else "failed")
    for (N, db), r in R.items():
        (a, ea), (b, ebb) = T.ms(r["d1_S"]), T.ms(r["d1"])
        add("D6", f"tagged particle, leg-1 mean n1 − n2, N={N}, Δβ={db}", "report", f"{a:.2f} ± {ea:.2f} with, {b:.2f} ± {ebb:.2f} without", "report")
    for (db, tau, _), r in Q.items():
        if db in (0.05, 0.1):
            n = R[(200, db)]
            add("D7", f"N=200, Δβ={db}: τ={tau} (stage 15) vs τ=5000", "report",
                "; ".join(f"{x} {T.ms(r[x])[0]:.4f} vs {T.ms(n[x])[0]:.4f}" for x in ("W", "O")), "report")
    c = {v: sum(x[4] == v for x in out) for v in ("passed", "failed", "report")}
    with open(os.path.join(T.DATA, "test_report_transition.md"), "w", encoding="utf8") as f:
        f.write(f"# Stage 24 test report: {c}\n\n| id | test | expected | measured | verdict |\n|---|---|---|---|---|\n")
        f.writelines("| " + " | ".join(x) + " |\n" for x in out)
    print(c)
    for x in out:
        if x[4] != "passed":
            print(*x, sep=" | ")
    # transition values; W = X (level 0) was added after seeing that the gap changes sign
    with open(os.path.join(T.DATA, "TR2_transition.csv"), "w", encoding="utf8") as f:
        f.write("# crossing dbeta of W/X - 1 = level (seed bootstrap error); level 0 added after the runs\nN,X,level,dbeta,err,found\n")
        for N in T.NS:
            for x in ("R", "F", "S", "O"):
                for lev in (0.0, 0.1):
                    r = T.boot_cross(R, N, lambda m: m["W"] / m[x] - 1, lev)
                    f.write(f"{N},{x},{lev},{r[0]:.4f},{r[1]:.4f},{r[2]:.2f}\n")
                    print(N, "W =", "1.1" if lev else "1.0", "x", x, "at %.4f +- %.4f (%.2f)" % r)
