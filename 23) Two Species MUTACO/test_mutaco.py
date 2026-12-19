"""test_mutaco.py - stage 23 tests M1-M7 (MUTACO_2SPECIES.md §E, metrics as in §F2), M7b (§F3), M8-M10 (MU3, §H).

Reads the S1/S2/S3 outputs in data/ (run mutaco23.py s1, s2, s3 first); prints a short summary and writes
the full table to data/test_report.md. Expected values and tolerances are the spec's; never edit them here.
Usage: ..\\.venv_mutaco\\Scripts\\python test_mutaco.py   (plain NumPy; any Python 3 with NumPy works)
"""
import json
import math
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
DATA = HERE / "data"
NAMES = ("delta", "beta0", "r")
LOWER = np.array([0.6, 0.22, 0.4])          # domain (spec §B)
UPPER = np.array([2.0, 0.32, 1.0])
RANGE = UPPER - LOWER
THETA_STAR = np.array([0.8, 0.29, 0.7])
H = np.array([0.14, 0.010, 0.06])           # central-difference steps (spec §C.2)


def read_csv(path):
    """# header lines skipped; returns (columns, list of row lists as strings)."""
    lines = [l.rstrip("\n") for l in open(path) if l.strip() and not l.startswith("#")]
    return lines[0].split(","), [l.split(",") for l in lines[1:]]


# ---------------------------------------------------------------- MU3 (spec §H) ----------
TARGETS = {1: (0.8, 0.29, 0.7), 2: (1.2, 0.315, 0.8), 3: (0.65, 0.26, 0.9)}
RUN = {1: "S3", 2: "MU3_T2", 3: "MU3_T3", 4: "MU3_T1r1", 5: "MU3_T1r2"}        # run id -> MUTACO tag (4, 5: T1 repeats)
BASE = {1: "MU3_T1", 2: "MU3_T2", 3: "MU3_T3", 4: "MU3_T1r1", 5: "MU3_T1r2"}       # run id -> baseline file prefix
RUN_TARGET = {1: 1, 2: 2, 3: 3, 4: 1, 5: 1}
METHODS = ("mutaco", "sobol", "bo", "npe", "abc")


def obs_y(tag):
    """(phase list, theta [n,3], y [n,20]) from data/<tag>_observations.csv."""
    cols, rows = read_csv(DATA / f"{tag}_observations.csv")
    return [r[1] for r in rows], np.array([r[2:5] for r in rows], float), np.array([r[5:] for r in rows], float)


def m7b(tag, res):
    """M7 with the target's seed noise added to the radius: rho^2 + sum_j (sem*_j / s_j)^2, s_j = initial-design std (ddof 1)."""
    ph, _, y = obs_y(tag)
    scale = np.maximum(y[[p == "initial" for p in ph]].std(axis=0, ddof=1), 1e-12)
    extra = float(np.sum((np.array(res["target_call"]["sem"]) / scale) ** 2))
    m = res["M7"]
    return m["residual_squared"] <= m["radius_squared"] + extra, m["residual_squared"], m["radius_squared"], extra


def mu3_table():
    """dict (run id, method) -> metrics; None where the run output is missing. Run ids 1-3 = T1-T3, 4-5 = T1 repeats."""
    out = {}
    for rid in RUN:
        k = RUN_TARGET[rid]
        for meth in METHODS:
            tag = RUN[rid] if meth == "mutaco" else f"{BASE[rid]}_{meth}"
            p = DATA / f"{tag}_results.json"
            if not p.exists() or not (DATA / f"{tag}_observations.csv").exists():
                out[(rid, meth)] = None; continue
            r = json.load(open(p))
            if "theta_hat" not in r:
                out[(rid, meth)] = None; continue
            ys, es = np.array(r["target_call"]["y"]), np.array(r["target_call"]["sem"])
            yf, ef = np.array(r["fresh_call"]["y"]), np.array(r["fresh_call"]["sem"])
            ph, th, y = obs_y(tag)
            best = np.minimum.accumulate(np.mean(np.abs(y - ys), axis=1))
            d = (np.array(r["theta_hat"]) - np.array(TARGETS[k])) / RANGE
            out[(rid, meth)] = {"tag": tag, "posterior_std": r.get("posterior_std"), "n_obs": len(ph), "mae": float(np.mean(np.abs(yf - ys))),
                              "mae_err": float(np.sqrt(np.sum(ef ** 2 + es ** 2)) / len(ys)),
                              "floor": float(np.mean(np.sqrt(2 / np.pi) * np.sqrt(ef ** 2 + es ** 2))),
                              "dtheta": d, "theta_hat": np.array(r["theta_hat"]),
                              "best_curve": {n: float(best[n - 1]) for n in (16, 24, 32, 40) if n <= len(best)},
                              "m7": (r["M7"]["feasible"], m7b(tag, r)) if "M7" in r else None}
    return out


def mu3_verdict(t, drop=()):
    """Spec §H rule (all baselines except `drop`): MUTACO survives if (i) its fresh MAE <= every baseline on >= 2 of 3 targets (root 2300000)
    and (ii) on T1 its 3-seed mean MAE is below each baseline's mean by more than max(se_MUTACO, se_baseline), se = sd/sqrt(3).
    Returns (survives, wins, t1 dict method -> (mean, se))."""
    base = [m for m in METHODS if m != "mutaco" and m not in drop]
    wins = [k for k in TARGETS if t[(k, "mutaco")]["mae"] <= min(t[(k, m)]["mae"] for m in base)]
    t1 = {}
    for m in METHODS:
        v = np.array([t[(rid, m)]["mae"] for rid in (1, 4, 5)])
        t1[m] = (float(v.mean()), float(v.std(ddof=1) / np.sqrt(len(v))))
    rep_ok = all(t1[m][0] - t1["mutaco"][0] > max(t1[m][1], t1["mutaco"][1]) for m in base)
    return len(wins) >= 2 and rep_ok, wins, t1


# ---------------------------------------------------------------- slow-bond observability (spec §I) ----------
WIDE = {"MU6_W1": 0.2, "MU6_W2": 0.7}          # wide-domain runs: tag -> r*
WIDE_R = (0.1, 1.0)
P2_TOL = 0.1 * (WIDE_R[1] - WIDE_R[0])         # P2: within 0.1 of the r range


def rc_mf(J):
    """Bond becomes the bottleneck where r/(1+r)^2 = J (MF capacity): r_c = [1 - 2J - sqrt(1 - 4J)]/(2J)."""
    return (1 - 2 * J - math.sqrt(1 - 4 * J)) / (2 * J)


def rscan():
    """S5_rscan.csv -> dict r, sn (as M3), sn_diff norms, J1, J1_sem at sign 0; None if missing. Also finite/complete flags."""
    p = DATA / "S5_rscan.csv"
    if not p.exists():
        return None
    cols, rows = read_csv(p)
    a = np.array(rows, float); i0 = cols.index("wall_s") + 1
    Y, E = a[:, i0:i0 + 20], a[:, i0 + 20:i0 + 40]
    rs = np.unique(a[:, 1]); sn, comp = [], []
    for r in rs:
        p_, m_ = (a[:, 1] == r) & (a[:, 2] == 1), (a[:, 1] == r) & (a[:, 2] == -1)
        dy, s2 = (Y[p_] - Y[m_])[0], (E[p_] ** 2 + E[m_] ** 2)[0]
        sn.append(np.linalg.norm(dy) / math.sqrt(s2.sum())); comp.append(dy ** 2 / s2.sum())
    c = a[a[:, 2] == 0]; c = c[np.argsort(c[:, 1])]
    return {"r": rs, "sn": np.array(sn), "comp": np.array(comp), "J1": c[:, 3], "J1_sem": c[:, 5], "J2": c[:, 4], "J2_sem": c[:, 6],
            "all_r": a[:, 1] + 0.03 * a[:, 2], "all_J1": a[:, 3], "n": len(a), "finite": bool(np.isfinite(a).all() and (E.sum(axis=1) > 0).all())}


def valley_extent(tag, floor):
    """Range of each parameter inside the valley (GP-predicted MAE <= map minimum + floor)."""
    v = np.load(DATA / f"{tag}_valley.npz")
    ok = v["mae"] <= v["mae"].min() + floor
    return [(float(v[n][ok.any(axis=ax)].min()), float(v[n][ok.any(axis=ax)].max())) for n, ax in (("delta", (1, 2)), ("beta0", (0, 2)), ("r", (0, 1)))]


def wide_runs():
    out = {}
    for tag, rs in WIDE.items():
        p = DATA / f"{tag}_results.json"
        if not p.exists():
            return None
        r = json.load(open(p))
        if "theta_hat" not in r:
            return None
        e1, e2 = np.array(r["target_call"]["sem"]), np.array(r["fresh_call"]["sem"])
        s = np.sqrt(e1 ** 2 + e2 ** 2); floor = float(np.mean(np.sqrt(2 / np.pi) * s))
        out[tag] = {"r_star": rs, "theta_star": r["theta_star"], "theta_hat": r["theta_hat"], "floor": floor, "M7": r["M7"]["feasible"],
                    "mae": float(np.mean(np.abs(np.array(r["fresh_call"]["y"]) - np.array(r["target_call"]["y"])))),
                    "mae_err": float(np.sqrt(np.sum(s ** 2)) / len(s)), "ext": valley_extent(tag, floor)}
    return out


def s2_table():
    """S2 calls -> dict (point, param, sign) -> (y[20], sem[20])."""
    cols, rows = read_csv(DATA / "S2_calls.csv")
    i0 = cols.index("wall_s") + 1
    M = (len(cols) - i0) // 2
    out = {}
    for r in rows:
        y = np.array(r[i0:i0 + M], float); e = np.array(r[i0 + M:i0 + 2 * M], float)
        out[(int(r[1]), r[2], int(r[3]))] = (y, e)
    return out


def sensitivities(t):
    """Per point p and parameter j: S/N_j = ||y+ - y-|| / sqrt(sum(sem+^2 + sem-^2)) (M3) and
    range-normalised derivative norm ||(y+ - y-)/(2h)|| * range (M4)."""
    sn = np.zeros((3, 3)); g = np.zeros((3, 3))
    for p in range(3):
        for j, name in enumerate(NAMES):
            (yp, ep), (ym, em) = t[(p, name, 1)], t[(p, name, -1)]
            dy = yp - ym
            sn[p, j] = np.linalg.norm(dy) / math.sqrt(np.sum(ep ** 2 + em ** 2))
            g[p, j] = np.linalg.norm(dy / (2 * H[j])) * RANGE[j]
    return sn, g


def cols_s2_names():
    cols, _ = read_csv(DATA / "S2_calls.csv")
    i0 = cols.index("wall_s") + 1
    return cols[i0:i0 + (len(cols) - i0) // 2]


def saturation(t, names):
    """Per component: fraction of S2 + S3 observations exactly at 0 or 1 (P_f, Q channels), std across observations,
    median S2 seed sem; flag if the bound fraction > 0.5 or std < median sem (channel carries no signal)."""
    Y = [v[0] for v in t.values()]
    E = np.array([v[1] for v in t.values()])
    p3 = DATA / "S3_observations.csv"
    if p3.exists():
        c3, r3 = read_csv(p3)
        if c3[5:] == names:
            Y += [np.array(r[5:], float) for r in r3]
    Y = np.array(Y)
    out = []
    for i, nm in enumerate(names):
        col = Y[:, i]
        fb = float(np.mean((col == 0) | (col == 1))) if not nm.startswith("spread") else 0.0
        sd, sem = float(col.std(ddof=1)), float(np.median(E[:, i]))
        out.append((nm, fb, sd, sem, fb > 0.5 or sd < sem))
    return out


def main():
    import sys
    sys.stdout.reconfigure(encoding="utf-8")
    rows, report = [], []
    add = lambda tid, test, exp, meas, verdict: rows.append((tid, test, exp, meas, verdict))

    s1 = json.load(open(DATA / "S1_results.json"))
    add("M1", "same theta + seed twice", "identical 20-vector",
        f"max |diff| = {s1['M1_max_abs_diff']:.3g}", "pass" if s1["M1_identical"] else "FAIL")

    cols, m2 = read_csv(DATA / "M2_comparison.csv")
    z = np.array([float(r[-1]) for r in m2])
    n2, n3 = int(np.sum(np.abs(z) > 2)), int(np.sum(np.abs(z) > 3))
    ok = n2 <= len(z) // 10 and n3 == 0
    add("M2", "adapter at (1, 0.275, 1) vs SP1 spread (5) + Q1 P_f (10)",
        "<= 1 in 10 beyond 2 sigma, none beyond 3 sigma",
        f"max |z| = {np.max(np.abs(z)):.2f}; {n2}/{len(z)} beyond 2; chi2/dof = {np.mean(z ** 2):.2f}", "pass" if ok else "FAIL")
    for r in m2:
        report.append(f"| M2{r[0]} Δβ={r[1]} τ={r[2]} | {float(r[5]):.4g} ± {float(r[6]):.2g} | {float(r[3]):.4g} ± {float(r[4]):.2g} | z = {float(r[7]):.2f} |")

    t = s2_table()
    sn, g = sensitivities(t)
    snm = sn.mean(axis=0)
    ys = np.array([v[0] for v in t.values()]); es = np.array([v[1] for v in t.values()])
    med = np.median(es, axis=0)
    comp_ratio = (ys.max(0) - ys.min(0)) / np.where(med > 0, med, np.nan)   # P_f = 1 exactly has sem 0
    ok = snm[0] >= 3 and snm[1] >= 3
    add("M3", "signal/noise per parameter (mean over 3 points)", "S/N >= 3 for delta, beta0 (r: report)",
        "S/N = " + ", ".join(f"{n} {v:.2f} ± {sn[:, j].std(ddof=1) / math.sqrt(3):.1f}" for j, (n, v) in enumerate(zip(NAMES, snm)))
        + f"; component range/median sem: min {np.nanmin(comp_ratio):.1f}, median {np.nanmedian(comp_ratio):.1f}",
        "pass" if ok else "FAIL")
    for p in range(3):
        report.append(f"| M3/M4 point {p} | S/N (δ, β0, r) = {sn[p, 0]:.1f}, {sn[p, 1]:.1f}, {sn[p, 2]:.1f} | "
                      f"‖∂y/∂θ̃‖ = {g[p, 0]:.3f}, {g[p, 1]:.3f}, {g[p, 2]:.3f} | |")
    gm = g.mean(axis=0)
    ratio = min(gm[0], gm[1]) / gm[2]
    # error of the norms from the derivative noise: sem of the 3 points (local variation dominates; quoted as spread)
    add("M4", "sensitivity norms (range-normalised, mean of 3 points)", "||dy/d delta||, ||dy/d beta0|| >= 3 ||dy/dr|| (report-type)",
        f"delta {gm[0]:.3f}, beta0 {gm[1]:.3f}, r {gm[2]:.3f}; min ratio {ratio:.1f}",
        "pass (report)" if ratio >= 3 else "fail (report)")

    sat = saturation(t, cols_s2_names())
    flagged = [r for r in sat if r[4]]
    add("SAT", "near-saturation per component (S2 + S3 obs): fraction at an exact bound 0/1, std vs median seed sem",
        "none flagged (report-type)", f"{len(flagged)} flagged" + (": " + ", ".join(r[0] for r in flagged) if flagged else ""),
        "pass (report)" if not flagged else "fail (report)")
    for nm, fb, sd, sem, fl in sat:
        report.append(f"| SAT {nm} | at bound {fb:.2f} | std {sd:.4g} vs sem {sem:.3g} | {'FLAG' if fl else ''} |")

    s3p = DATA / "S3_results.json"
    if not s3p.exists():
        for tid in ("M5", "M6", "M7"):
            add(tid, "B40", "", "S3 output missing", "not tested")
    else:
        s3 = json.load(open(s3p))
        if "theta_hat" not in s3:
            for tid in ("M5", "M6", "M7"):
                add(tid, "B40", "", f"no recommendation (status {s3['status']})", "not tested")
        else:
            ystar = np.array(s3["target_call"]["y"]); estar = np.array(s3["target_call"]["sem"])
            yf = np.array(s3["fresh_call"]["y"]); ef = np.array(s3["fresh_call"]["sem"])
            mae = float(np.mean(np.abs(yf - ystar))); noise = float(np.mean(estar))
            mae_err = float(np.sqrt(np.sum(ef ** 2 + estar ** 2)) / len(ystar))
            add("M5", "MAE of fresh simulation at theta_hat vs target", f"<= 2 x seed noise = {2 * noise:.4f} (report-type)",
                f"MAE = {mae:.4f} ± {mae_err:.4f} ({mae / noise:.2f} x noise)", "pass (report)" if mae <= 2 * noise else "fail (report)")
            th = np.array(s3["theta_hat"]); d = (th - THETA_STAR) / RANGE
            ok = abs(d[0]) <= 0.1 and abs(d[1]) <= 0.1
            add("M6", "(theta_hat - theta*)/range", "delta, beta0 <= 0.1; r report",
                ", ".join(f"{n} {v:+.3f}" for n, v in zip(NAMES, d)), "pass" if ok else "FAIL")
            m7 = s3["M7"]
            add("M7", "theta* compatible under final GP (beta = 2)", "pass",
                f"||r||^2 = {m7['residual_squared']:.3g}, rho^2 = {m7['radius_squared']:.3g}, margin {m7['margin']:.3g}",
                "pass" if m7["feasible"] else "FAIL")
            report.append(f"| θ̂ vs θ* | θ̂ = ({th[0]:.4f}, {th[1]:.4f}, {th[2]:.4f}) | θ* = (0.8, 0.29, 0.7) | status {s3['status']} |")

    if s3p.exists() and "M7" in json.load(open(s3p)):
        ok, r2, rho2, ex = m7b("S3", json.load(open(s3p)))
        add("M7b", "M7 with target seed noise in the radius (post hoc, §F3)", "pass (report-type)",
            f"||r||^2 = {r2:.3g} vs rho^2 + ||sigma*||^2 = {rho2:.3g} + {ex:.3g}", "pass (report)" if ok else "fail (report)")

    t = mu3_table()
    have = [v for v in t.values() if v]
    if len(have) < len(t):
        missing = [f"run {k} {m}" for (k, m), v in t.items() if not v]
        for tid in ("M8", "M9", "M10"):
            add(tid, "MU3 benchmark", "", "missing runs: " + ", ".join(missing), "not tested")
    else:
        n_ok = sum(v["n_obs"] == 40 for v in have)
        nt = len(have)
        add("M8", "each MU3 run has 40 observations", f"{nt}/{nt}", f"{n_ok}/{nt}", "pass" if n_ok == nt else "FAIL")
        e_ok = sum(math.isfinite(v["mae_err"]) and v["mae_err"] > 0 for v in have)
        add("M9", "each fresh MAE has a finite seed error > 0", f"{nt}/{nt}", f"{e_ok}/{nt}", "pass" if e_ok == nt else "FAIL")
        surv, wins, t1 = mu3_verdict(t)
        add("M10", "verdict by the pre-written rule (§H, 4 baselines)", "computed", "MUTACO " + ("survives" if surv else "does not survive")
            + f" (best on targets {wins or 'none'}; T1 3-seed mean MAE " + ", ".join(f"{m} {a:.4f} ± {e:.4f}" for m, (a, e) in t1.items())
            + "; without ABC / without NPE: " + " / ".join("survives" if mu3_verdict(t, (m,))[0] else "does not survive" for m in ("abc", "npe")) + ")", "pass")
        for k in RUN:
            report.append(f"| MU3 run {k} (T{RUN_TARGET[k]} {TARGETS[RUN_TARGET[k]]}) | F = {t[(k, 'mutaco')]['floor']:.4f} | " + "; ".join(
                f"{m} MAE {t[(k, m)]['mae']:.4f} ± {t[(k, m)]['mae_err']:.4f}, dθ/range "
                + " ".join(f"{x:+.3f}" for x in t[(k, m)]['dtheta']) for m in METHODS) + " | |")
            m7 = t[(k, "mutaco")]["m7"]
            for m in ("npe", "abc"):
                report.append(f"| MU3 run {k} {m.upper()} posterior std | " + " ".join(f"{x:.3g}" for x in t[(k, m)]["posterior_std"]) + " | (δ, β0, r) | |")
            report.append(f"| MU3 run {k} M7 / M7b | {'pass' if m7[0] else 'fail'} / {'pass' if m7[1][0] else 'fail'} | "
                          f"best MAE vs calls 16/24/32/40: " + "; ".join(
                              f"{m} " + "/".join(f"{v:.4f}" for v in t[(k, m)]['best_curve'].values()) for m in METHODS) + " | |")

    sc, wd = rscan(), wide_runs()
    if sc is None:
        for tid in ("M11", "M12", "M14"):
            add(tid, "slow-bond r-scan (§I)", "", "S5_rscan.csv missing", "not tested")
    else:
        add("M11", "r-scan complete with finite errors (§I)", "30 calls, all finite, errors > 0", f"{sc['n']} calls, finite = {sc['finite']}",
            "pass" if sc["n"] == 30 and sc["finite"] else "FAIL")
        ib = int(np.argmin(np.abs(sc["r"] - 0.7)))
        J, eJ = sc["J1"][ib], sc["J1_sem"][ib]
        rc = rc_mf(J); erc = abs(rc_mf(J + eJ) - rc_mf(J - eJ)) / 2
        hi, lo = sc["r"] >= 0.4 - 1e-9, sc["r"] <= rc + 1e-9
        ok = bool((sc["sn"][hi] < 1).all() and (sc["sn"][lo] > 3).all())
        add("M12", "P1: S/N_r < 1 for r >= 0.4 and > 3 for r <= r_c (§I)", "both hold (report-type)",
            "S/N_r = " + ", ".join(f"{r:g}: {s:.2f}" for r, s in zip(sc["r"], sc["sn"])), "pass (report)" if ok else "fail (report)")
        add("M14", "r_c from measured J1 at the base point (r = 0.7) vs MF 0.25 (§I)", "report",
            f"J1 = {J:.4f} ± {eJ:.4f} -> r_c = {rc:.3f} ± {erc:.3f}; from J1(r = 1) = {sc['J1'][-1]:.4f}: {rc_mf(sc['J1'][-1]):.3f}", "pass (report)" if abs(rc - 0.25) <= 0.03 else "fail (report)")
        for i, r in enumerate(sc["r"]):
            top = np.argsort(sc["comp"][i])[::-1][:3]
            report.append(f"| r-scan r = {r:g} | J1 = {sc['J1'][i]:.4f} ± {sc['J1_sem'][i]:.4f}, J2 = {sc['J2'][i]:.4f} ± {sc['J2_sem'][i]:.4f}, j_max = {r / (1 + r) ** 2:.4f} | "
                          f"S/N = {sc['sn'][i]:.2f}; largest parts: " + ", ".join(f"{cols_s2_names()[k]} {sc['comp'][i][k] / sc['comp'][i].sum():.0%}" for k in top) + " | |")
    if wd is None:
        add("M13", "P2: wide-domain MUTACO (§I)", "", "missing run", "not tested")
    else:
        a, b = (abs(wd[t]["theta_hat"][2] - wd[t]["r_star"]) for t in WIDE)
        add("M13", "P2: r* = 0.2 recovered within 0.09, r* = 0.7 not (§I)", "both hold (report-type)",
            "; ".join(f"r* = {w['r_star']}: r_hat = {w['theta_hat'][2]:.3f}, valley r {w['ext'][2][0]:.2f} to {w['ext'][2][1]:.2f}" for w in wd.values()),
            "pass (report)" if a <= P2_TOL and b > P2_TOL else "fail (report)")
        for t, w in wd.items():
            report.append(f"| {t} θ* = {tuple(w['theta_star'])} | θ̂ = " + ", ".join(f"{x:.4f}" for x in w["theta_hat"]) +
                          f" | fresh MAE {w['mae']:.4f} ± {w['mae_err']:.4f}, F = {w['floor']:.4f}, M7 {'pass' if w['M7'] else 'fail'}; valley " +
                          ", ".join(f"{n} {e[0]:.3g} to {e[1]:.3g}" for n, e in zip(("δ", "β0", "r"), w["ext"])) + " | |")

    lines = ["# Stage 23 test report (test_mutaco.py)", "", "| test | description | expected | measured | verdict |",
             "|---|---|---|---|---|"] + [f"| {a} | {b} | {c} | {d} | {e} |" for a, b, c, d, e in rows] + \
            ["", "## Details", "", "| item | reference / value | ours | z |", "|---|---|---|---|"] + report
    (DATA / "test_report.md").write_text("\n".join(lines) + "\n", encoding="utf-8")
    np_ = sum(r[4] == "pass" for r in rows); nf = sum(r[4] == "FAIL" for r in rows)
    nr = sum("report" in r[4] for r in rows); nt = sum(r[4] == "not tested" for r in rows)
    for r in rows:
        print(f"{r[0]}: {r[4]} - {r[3]}")
    print(f"stage 23: {np_} pass / {nf} FAIL / {nr} report / {nt} not tested -> data/test_report.md")


if __name__ == "__main__":
    main()
