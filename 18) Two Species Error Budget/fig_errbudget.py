"""fig_errbudget.py - stage 18 figures FD1-FD8 (ERRBUDGET_FIGURES.md) from data/results.pkl and the TE22 table.
PNG 300 dpi in figures/ and the collection folder; numbers for the captions in data/fig_summary_errbudget.txt.
  py -3.12 fig_errbudget.py
"""
import os
for _v in ("OMP_NUM_THREADS", "MKL_NUM_THREADS", "OPENBLAS_NUM_THREADS"):
    os.environ[_v] = "1"
import csv
import math
import pickle
import shutil
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

sys.dont_write_bytecode = True
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import errbudget as E   # noqa: E402

FIG = os.path.join(HERE, "figures")
COLL = os.path.join(E.CODE, "..", "figures", "18) Two Species Error Budget")
SUM = []
C = ["#1f77b4", "#d62728", "#2ca02c", "#9467bd", "#ff7f0e", "#8c564b"]


def band(ax, x, y, e, c, label, ls="-", marker="o"):
    x, y, e = map(lambda v: np.asarray(v, float), (x, y, e))
    ax.plot(x, y, ls, color=c, marker=marker, ms=4, label=label)
    ax.fill_between(x, y - e, y + e, color=c, alpha=0.2, lw=0)


def save(fig, name):
    os.makedirs(FIG, exist_ok=True)
    os.makedirs(COLL, exist_ok=True)
    p = os.path.join(FIG, name)
    fig.savefig(p, dpi=300, bbox_inches="tight")
    plt.close(fig)
    shutil.copyfile(p, os.path.join(COLL, name))


def fd1(e4):
    fig, axs = plt.subplots(1, 2, figsize=(10, 4))
    for ax, db, mf in zip(axs, E.EB4_DB, (0.2833, 0.1321)):
        x = 1 / np.array(E.EB4_N, float)
        for c, est, lab in zip(C, ("window", "robust", "front"), ("window fit", "jump-robust", "averaged front (level 0.5)")):
            band(ax, x, [e4["points"][(N, db)][est][0] for N in E.EB4_N], [e4["points"][(N, db)][est][1] for N in E.EB4_N], c, lab)
            cv = e4["conv"].get((db, est))
            if cv:
                xx = np.linspace(0, x.max(), 50)
                ax.plot(xx, cv["v_inf"] + cv["slope"] * xx, ":", color=c, lw=1)
        ax.plot(x, [e4["points"][(N, db)]["V_dwt"] for N in E.EB4_N], "s--", color=C[3], ms=4, label="V from measured plateaus")
        ax.axhline(mf, color="k", ls="--", lw=1, label="mean-field front speed")
        ax.set_xlabel("1/N (inverse sites)")
        ax.set_ylabel("shock speed (sites per unit time)")
        ax.set_title(f"Δβ = {db}")
        ax.set_xlim(left=0)
        SUM.append(f"FD1 db {db}: " + "; ".join(f"N {N}: window {e4['points'][(N, db)]['window'][0]:.4f}, robust "
                   f"{e4['points'][(N, db)]['robust'][0]:.4f}, front {e4['points'][(N, db)]['front'][0]:.4f}, Vdwt {e4['points'][(N, db)]['V_dwt']:.4f}"
                   for N in E.EB4_N) + "; extrapolations " + "; ".join(f"{k[1]} {v.get('v_inf', v.get('intercept')):.4f}+-{v['err']:.4f}"
                   for k, v in e4["conv"].items() if k[0] == db))
    axs[0].legend(fontsize=7, loc="lower right")
    save(fig, "FD1_shock_estimators_vs_invN.png")


def fd2(e3):
    fig, axs = plt.subplots(1, 2, figsize=(10, 4))
    for ax, db in zip(axs, (0.1, 0.05)):
        keys = sorted(k for k in e3["study"] if k[1] == db)
        x = np.array([1 / k[0] for k in keys])
        for c, m, lab in zip(C, ("d29", "inflection", "thr10", "thr25"), ("D29 line fit", "inflection (sigmoid)", "10 % of saturated area", "25 % of saturated area")):
            y = [e3["study"][k]["best"][m] for k in keys]
            e = [e3["study"][k]["err"][m] for k in keys]
            band(ax, x, y, e, c, lab)
            f = e3["fits"].get((db, m), {}).get("1/N")
            if f:
                xx = np.linspace(0, x.max(), 50)
                ax.plot(xx, f["params"][0] + f["params"][1] * xx, ":", color=c, lw=1)
        ax.set_xlabel("1/N (inverse sites)")
        ax.set_ylabel("hysteresis onset τ_c/N")
        ax.set_title(f"Δβ = {db}")
        ax.set_xlim(left=0)
        SUM.append(f"FD2 db {db}: " + "; ".join(f"N {k[0]}: d29 {e3['study'][k]['best']['d29']:.3f}+-{e3['study'][k]['err']['d29']:.3f}, "
                   f"infl {e3['study'][k]['best']['inflection']:.3f}, thr10 {e3['study'][k]['best']['thr10']:.3f}, S2 {e3['study'][k]['S2']:.3f}" for k in keys))
    axs[0].legend(fontsize=7)
    save(fig, "FD2_onset_vs_invN.png")


def fd3(e3):
    ks = [k for k in ((100, 0.1), (200, 0.1)) if k in e3["study"]]
    fig, axs = plt.subplots(1, len(ks), figsize=(5 * len(ks), 4))
    vals = np.concatenate([e3["study"][k]["grid"].ravel() for k in ks])
    vmin, vmax = np.nanmin(vals), np.nanmax(vals)
    for ax, k in zip(np.atleast_1d(axs), ks):
        im = ax.pcolormesh(E.WIN_HI, E.WIN_LO, e3["study"][k]["grid"], vmin=vmin, vmax=vmax, shading="nearest", cmap="viridis")
        ax.add_patch(plt.Rectangle((0.01 - 0.001, 0.002 - 0.00025), 0.002, 0.0005, fill=False, ec="w", lw=1.5))
        ax.set_xlabel("upper window bound on A/N²")
        ax.set_ylabel("lower window bound on A/N²")
        ax.set_title(f"N = {k[0]}, Δβ = {k[1]}")
    fig.colorbar(im, ax=axs, label="onset τ_c/N (D29 line fit)")
    save(fig, "FD3_onset_window_maps.png")


def fd4(e1):
    pts = [k for k in e1 if k != "EB6"]
    fig, axs = plt.subplots(1, 2, figsize=(10, 4))
    for c, db in zip(C, (0.1, 0.05)):
        ks = sorted(k for k in pts if k[0] == db)
        x = [k[1] / 200 for k in ks]
        band(axs[0], x, [e1[k]["tau_int"]["sign"][0] for k in ks], [e1[k]["tau_int"]["sign"][1] for k in ks], c, f"sign of m, Δβ = {db}")
        band(axs[0], x, [e1[k]["tau_int"]["m"][0] for k in ks], [e1[k]["tau_int"]["m"][1] for k in ks], c, f"m, Δβ = {db}", ls="--", marker="s")
        for j, o in enumerate(("spread", "A")):
            axs[1].plot(x, [e1[k]["stats"][o]["R"] for k in ks], "o-" if o == "A" else "s--", color=c, label=f"{'area' if o == 'A' else 'spread'}, Δβ = {db}")
    axs[1].axhspan(0.7, 1.4, color="0.85", lw=0)
    axs[0].set_yscale("log")
    axs[0].set_xlabel("τ/N"); axs[0].set_ylabel("τ_int (periods)")
    axs[1].set_xlabel("τ/N"); axs[1].set_ylabel("σ_seed / σ_block")
    axs[0].legend(fontsize=7); axs[1].legend(fontsize=7)
    save(fig, "FD4_tau_int_and_honesty.png")
    SUM.append("FD4: " + "; ".join(f"{k}: tau_int sign {e1[k]['tau_int']['sign'][0]:.3g}, m {e1[k]['tau_int']['m'][0]:.3g}, R_A {e1[k]['stats']['A']['R']:.2f}" for k in sorted(pts)))


def fd5():
    fig, axs = plt.subplots(1, 2, figsize=(10, 4))
    for ax, tau in zip(axs, (140, 2000)):
        for c, k, lab in ((C[0], 0, "empty start"), (C[1], 1, "all-1 start")):
            d = E.eb1_file(E.run_path(f"EB1_db0.1_tau{tau}_s{k}"))
            y = d["n1"] + d["n2"]
            nb = min(y.size, max(1, 300 // d["k"]))
            ax.plot(d["k"] * np.arange(1, nb + 1), np.cumsum(y[:nb]) / np.arange(1, nb + 1), color=c, label=lab)
            ax.axvline(d["k"] * E.mser5(y), color=c, ls=":", lw=1)
        ax.axvline(E.cut0(tau), color="k", ls="--", lw=1, label="warm-up rule")
        ax.set_xlabel("periods"); ax.set_ylabel("running mean of n1 + n2 per period")
        ax.set_title(f"N = 200, Δβ = 0.1, τ = {tau}")
    axs[0].legend(fontsize=7)
    save(fig, "FD5_transient_mser.png")


def fd6(e1):
    fig, ax = plt.subplots(figsize=(5, 4))
    k = (0.1, 610)
    rl = e1[k]["runlength"]
    T = np.array([r[0] for r in rl], float) * 610
    for c, (j, o) in zip(C, enumerate(E.OBS)):
        s = np.array([r[1][j] for r in rl])
        ax.loglog(T, s / s[0], "o-", color=c, label=o)
    ax.loglog(T, (T / T[0]) ** -0.5, "k--", lw=1, label="T^(-1/2)")
    ax.set_xlabel("run length T (time units)"); ax.set_ylabel("σ_seed relative to the full run")
    ax.legend(fontsize=7)
    save(fig, "FD6_error_vs_runlength.png")


def fd7(e5):
    pulls = np.array([v[0] / v[1] for r in e5.values() for kk, v in r["comp"].items() if kk != "p_chi2" and v[1] > 0])
    fig, ax = plt.subplots(figsize=(5, 4))
    ax.hist(pulls, bins=np.linspace(-4, 4, 17), density=True, color=C[0], alpha=0.6, label="naive − BKL pulls")
    xx = np.linspace(-4, 4, 200)
    ax.plot(xx, np.exp(-xx ** 2 / 2) / math.sqrt(2 * math.pi), "k--", label="unit Gaussian")
    ax.set_xlabel("pull (difference / σ)"); ax.set_ylabel("probability density")
    ax.legend(fontsize=7)
    save(fig, "FD7_bkl_vs_naive_pulls.png")
    SUM.append(f"FD7: {pulls.size} pulls, mean {pulls.mean():+.2f}, rms {math.sqrt(np.mean(pulls ** 2)):.2f}; CPU naive/BKL " +
               ", ".join(f"{k} {r['cpu_ratio']:.2f}" for k, r in e5.items()))


def fd8():
    rows = list(csv.reader(l for l in open(os.path.join(E.DATA, "TE22_error_budget.csv")) if l[0] != "#"))
    hd, rows = rows[0], rows[1:]
    rows = [r for r in rows if r[1] != "18"]
    fig, ax = plt.subplots(figsize=(7, 0.3 * len(rows) + 1))
    ix = {c: hd.index(c) for c in ("sigma_stat", "S1_estimator", "S2_window", "S3_grid")}
    num = lambda s: float(s.split()[0]) if s and s.split()[0].replace(".", "", 1).isdigit() else 0.0
    for i, r in enumerate(rows):
        v = abs(num(r[hd.index("value")])) or 1
        left = 0
        for c, k in zip(C, ix):
            w = num(r[ix[k]]) / v
            ax.barh(i, w, left=left, color=c, label=k if i == 0 else None)
            left += w
    ax.set_yticks(range(len(rows)), [r[0] for r in rows], fontsize=7)
    ax.set_xlabel("relative uncertainty (stacked parts, fraction of the value)")
    ax.legend(fontsize=7)
    save(fig, "FD8_error_budget_bars.png")


def main():
    R = pickle.load(open(os.path.join(E.DATA, "results.pkl"), "rb"))
    fd1(R["EB4"]); fd2(R["EB3"]); fd3(R["EB3"]); fd4(R["EB1"]); fd5(); fd6(R["EB1"]); fd7(R["EB5"]); fd8()
    with open(os.path.join(E.DATA, "fig_summary_errbudget.txt"), "w", encoding="utf-8") as f:
        f.write("\n".join(SUM) + "\n")
    print("figures FD1-FD8 written")


if __name__ == "__main__":
    main()
