"""fig_transition.py - stage 24 figures TR1-TR3 and captions (data/results.pkl). Run: py -3.12 fig_transition.py
--report: only TR1 at print size -> figures/report/shock_speed.png."""
import os
import pickle
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

import transition as T

R = pickle.load(open(os.path.join(T.DATA, "results.pkl"), "rb"))
OUT = os.path.join(T.HERE, "figures")
REPORT_DIR = os.path.join(T.CODE, "..", "figures", "report")
# Report copy (--report): drawn 1:1 at its print width [inches]; reads saved data only, writes only figures/report/<name>.png.
REPORT_RC = {"font.size": 7, "axes.labelsize": 7, "axes.titlesize": 7, "xtick.labelsize": 6.5, "ytick.labelsize": 6.5,
             "legend.fontsize": 6.5, "axes.linewidth": 0.6, "xtick.major.width": 0.6, "ytick.major.width": 0.6,
             "xtick.minor.width": 0.4, "ytick.minor.width": 0.4, "axes.labelpad": 2, "legend.handlelength": 1.6}
x = np.array(T.DBS)
STYLE = {"W": ("#D55E00", "o", "window fit, majority locator (W)"), "O": ("#000000", "s", "window fit, old queue only (O)"),
         "S": ("#0072B2", "^", "second-class particle, new queue (S)"), "R": ("#009E73", "v", "jump-robust (R)"),
         "F": ("#CC79A7", "D", "phase-averaged front (F)")}


def line(ax, y, e, c, m, lab, ls="-", ms=4.5, lw=1.5):
    ax.plot(x, y, color=c, marker=m, ms=ms, lw=lw, ls=ls, label=lab)
    ax.fill_between(x, y - e, y + e, color=c, alpha=0.2, lw=0)


def series(N, k):
    return np.array([T.ms(R[(N, d)][k]) for d in x]).T


def tr1(report=False):
    fig, axs = plt.subplots(1, 2, figsize=(3.40, 3.3) if report else (9.5, 4.4), sharey=True)
    size = {"ms": 2.5, "lw": 0.9} if report else {}
    for ax, N in zip(axs, T.NS):
        for k, (c, m, lab) in STYLE.items():
            y, e = series(N, k)
            n = x <= 0.101 if k == "F" else np.ones(x.size, bool)      # F: level 0.5 is below the plateau above 0.1
            line(ax, np.where(n, y, np.nan), e, c, m, lab, **size)
        ax.plot(x, series(N, "V")[0], color="0.5", ls="--", lw=0.9 if report else 1.2, label="domain-wall value for the old queue")
        ax.set_xlabel(r"drive amplitude $\Delta\beta$")
        ax.set_title(f"N = {N}", fontsize=7 if report else 10)
    axs[0].set_ylabel("shock speed (sites per time unit)")
    h, l = axs[0].get_legend_handles_labels()
    if report:
        fig.legend(h, l, loc="lower center", ncol=1, frameon=False, labelspacing=0.25)
        fig.tight_layout(rect=(0, 0.26, 1, 1), pad=0.3)
        fig.savefig(os.path.join(REPORT_DIR, "shock_speed.png"), dpi=300)
        return
    fig.legend(h, l, loc="lower center", ncol=3, fontsize=8, frameon=False)
    fig.tight_layout(rect=(0, 0.12, 1, 1))
    fig.savefig(os.path.join(OUT, "TR1_speed_estimators.png"), dpi=300)


def tr2():
    fig, axs = plt.subplots(1, 2, figsize=(9.5, 4))
    for N, c, m in zip(T.NS, ("#0072B2", "#D55E00"), "os"):
        g = np.array([T.ms(R[(N, d)]["W"] / R[(N, d)]["O"] - 1) for d in x]).T
        line(axs[0], 100 * g[0], 100 * g[1], c, m, f"N = {N}")
        line(axs[1], *series(N, "flipfrac"), c, m, f"N = {N}")
    axs[0].axhline(0, color="0.6", lw=0.8)
    axs[0].axhline(10, color="0.6", lw=0.8, ls="--")
    axs[0].set_ylabel("(W − O) / O  (%)")
    axs[1].set_ylabel("fraction of window fits with a majority flip")
    for a in axs:
        a.set_xlabel(r"drive amplitude $\Delta\beta$")
        a.legend(frameon=False)
    fig.tight_layout()
    fig.savefig(os.path.join(OUT, "TR2_gap_and_flips.png"), dpi=300)


def tr3():
    fig, ax = plt.subplots(figsize=(5.6, 4.2))
    for N, ls in zip(T.NS, ("-", "--")):
        for k, c, m, lab in (("t_flip", "#0072B2", "o", "majority flips"), ("t_exit", "#D55E00", "s", "old queue reaches 0.9 N")):
            y, e = series(N, k)
            line(ax, y / N, e / N, c, m, f"{lab}, N = {N}", ls)
    ax.set_xlabel(r"drive amplitude $\Delta\beta$")
    ax.set_ylabel(r"time after the switch, $t/N$")
    ax.legend(frameon=False, fontsize=8)
    fig.tight_layout()
    fig.savefig(os.path.join(OUT, "TR3_flip_and_exit_times.png"), dpi=300)


if __name__ == "__main__":
    if "--report" in sys.argv:
        os.makedirs(REPORT_DIR, exist_ok=True)
        with plt.rc_context(REPORT_RC):
            tr1(report=True)
        sys.exit()
    tr1(); tr2(); tr3()
    par = f"β₀ = {T.B0}, α = δ = 1, τ = 25N, {T.SEEDS} seeds; bands: ± 1 standard error over seeds."
    w = {N: (T.ms(R[(N, 0.1)]["W"])[0], T.ms(R[(N, 0.1)]["O"])[0], T.ms(R[(N, 0.1)]["S"])[0]) for N in T.NS}
    with open(os.path.join(HERE := T.HERE, "TRANSITION_FIGURES.md"), "w", encoding="utf8") as f:
        f.write("# Stage 24 figure captions (written by fig_transition.py)\n\n"
                f"**TR1.** Shock speed against drive amplitude for five estimators. At Δβ = 0.1 (W, O, S): " +
                "; ".join(f"N = {N}: {a:.3f}, {b:.3f}, {c:.3f}" for N, (a, b, c) in w.items()) +
                ". F is not drawn above 0.1, where its level (0.5) is no longer above the density behind the new queue. "
                "Dashed: 1 − ρ_L − ρ_R with ρ_R = 1 − (β₀ + Δβ) and ρ_L measured. " + par + "\n\n"
                "**TR2.** Left: excess of the window fit over the same fit made on the old queue only; dashed line 10 %. "
                "Right: fraction of window fits during which the majority species changes. " + par + "\n\n"
                "**TR3.** Time after the switch at which the majority species changes and at which the old queue's wall reaches 0.9 N, in units of N. " + par + "\n")
