"""fig_appendix.py - appendix figures AP1-AP3 of stage 22 (APPENDIX_2SPECIES.md F). Version 1.1.
Reads data/results_appendix.pkl (appendix.py analyse); writes figures/AP*.png (300 dpi) and the
data-written captions to data/fig_summary_appendix.txt. Bands, no error bars; no text in the plot area.
--report: only AP3 (both panels) at print size -> figures/report/swap_rate.png.
Exact N = 4, 6 lines of AP3: read from data/exact_J1_delta.csv; solved and saved there if the file is missing.
"""
import csv
import os
import pickle
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt                              # noqa: E402
import numpy as np                                           # noqa: E402
from matplotlib.ticker import FixedLocator, NullFormatter, ScalarFormatter   # noqa: E402

sys.dont_write_bytecode = True
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import appendix as A                                         # noqa: E402
import exact_lk as E                                         # noqa: E402

FIG = os.path.join(HERE, "figures")
REPORT_DIR = os.path.join(HERE, "..", "..", "figures", "report")
# Report copy (--report): drawn 1:1 at its print width [inches]; reads saved data only, writes only figures/report/<name>.png.
REPORT_RC = {"font.size": 7, "axes.labelsize": 7, "axes.titlesize": 7, "xtick.labelsize": 6.5, "ytick.labelsize": 6.5,
             "legend.fontsize": 6.5, "axes.linewidth": 0.6, "xtick.major.width": 0.6, "ytick.major.width": 0.6,
             "xtick.minor.width": 0.4, "ytick.minor.width": 0.4, "axes.labelpad": 2, "legend.handlelength": 1.6}
EXACT_CSV = os.path.join(A.DATA, "exact_J1_delta.csv")       # exact static J1(delta), N = 4, 6
COL = ["#1f4e79", "#c55a11", "#548235", "#7030a0"]
CAP = []


def curve(ax, rows, q, label, c, scale=1.0, marker="o", ms=4, lw=1.2):
    x = np.array([r["tauN"] for r in rows], float)
    y = np.array([r[q][0] for r in rows], float) * scale
    e = np.array([r[q][1] for r in rows], float) * scale
    ok = np.isfinite(y)
    ax.plot(x[ok], y[ok], marker=marker, ms=ms, lw=lw, color=c, label=label)
    ax.fill_between(x[ok], (y - e)[ok], (y + e)[ok], color=c, alpha=0.2, lw=0)


def save(fig, name):
    os.makedirs(FIG, exist_ok=True)
    fig.savefig(os.path.join(FIG, name), dpi=300, bbox_inches="tight")
    plt.close(fig)


def ap1(R):
    fig, ax = plt.subplots(1, 3, figsize=(12, 3.6))
    sets = (("B0", "MT19937, BKL"), ("RA", "xoshiro256**, BKL"), ("NV", "MT19937, naive"))
    for (k, lab), c, m in zip(sets, COL, "osd"):
        curve(ax[0], R[k], "spread", lab, c, marker=m)
        curve(ax[1], R[k], "A", lab, c, marker=m)
    for k, lab, c in (("RA", "xoshiro − MT", COL[1]), ("NV", "naive − BKL", COL[2])):
        x = [r["tauN"] for r in R[k]]
        for q, m in (("spread", "o"), ("A", "s")):
            zz = [A_z(a[q], b[q]) for a, b in zip(R[k], R["B0"])]
            ax[2].plot(x, zz, m, color=c, ms=4, label=f"{lab}, {'spread' if q == 'spread' else 'area'}")
    ax[2].axhspan(-2, 2, color="0.85", lw=0)
    for a, yl in zip(ax, ("spread $\\bar\\Delta$ (particles)", "one-lobe area $A/N^2$", "z-score")):
        a.set_xscale("log"); a.set_xlabel("$\\tau/N$ (dimensionless)"); a.set_ylabel(yl)
    ax[0].legend(loc="upper left", bbox_to_anchor=(0, 1.3), ncol=3, frameon=False, fontsize=8)
    ax[2].legend(loc="upper left", bbox_to_anchor=(0, 1.3), ncol=2, frameon=False, fontsize=7)
    save(fig, "AP1_rng_naive.png")
    CAP.append(f"AP1: spread and one-lobe area vs tau/N for MT19937-BKL, xoshiro256**-BKL and MT19937-naive; right: z-scores "
               f"against MT-BKL (grey band |z| < 2). N = {A.N}, beta0 = {A.B0}, dbeta = {A.DB}, 2 seeds x 20 blocks per point; "
               f"bands = 1 sigma.")


def A_z(a, b):
    d = np.hypot(a[1], b[1])
    return (a[0] - b[0]) / d if np.isfinite(d) and d > 0 else np.nan


def ap2(R):
    fig, ax = plt.subplots(1, 2, figsize=(9, 3.6))
    for o, c in zip(A.OMEGAS, COL):
        curve(ax[0], R.get(f"LK_O{o}", []), "A", f"$\\Omega$ = {o}", c)
        p = R["static"].get(f"LK_O{o}_static")
        if p:
            x = (np.arange(A.N) + 0.5) / A.N
            ax[1].plot(x, p["rho1"], color=c, lw=1.2, label=f"$\\rho_1$, $\\Omega$ = {o}")
            ax[1].plot(x, p["rho2"], color=c, lw=1.2, ls="--")
    ax[0].set_xscale("log"); ax[0].set_xlabel("$\\tau/N$ (dimensionless)"); ax[0].set_ylabel("one-lobe area $A/N^2$")
    ax[1].set_xlabel("position $x = i/N$"); ax[1].set_ylabel("static density $\\rho_1$ (solid), $\\rho_2$ (dashed)")
    ax[0].legend(loc="upper left", bbox_to_anchor=(0, 1.22), ncol=4, frameon=False, fontsize=8)
    save(fig, "AP2_langmuir.png")
    ons = ", ".join(f"{o}: {R.get(f'LK_O{o}_onset', (np.nan,))[0]:.1f}" for o in A.OMEGAS)
    CAP.append(f"AP2: Langmuir kinetics + square-wave drive. Left: one-lobe area vs tau/N for Omega = omegaD N = "
               f"{', '.join(map(str, A.OMEGAS))} (omegaA = omegaD/2, isotherm 1/4 per species); onsets (A/N^2 = 0.005) {ons}. "
               f"Right: static profiles (beta = {A.B0}). N = {A.N}, dbeta = {A.DB}, 2 seeds x 20 blocks; bands = 1 sigma.")


def exact_lines():
    """Exact static J1 on the delta grid of AP3: {"delta": grid, 4: J1, 6: J1} (3^N states, exact_lk.static)."""
    if not os.path.exists(EXACT_CSV):
        dd = np.linspace(0.02, 1.0, 50)
        J = {n: [E.static(n, A.B0, delta=d)["J1"] for d in dd] for n in (4, 6)}
        with open(EXACT_CSV, "w", encoding="utf-8", newline="\n") as f:
            f.write("# exact static current J1 (per unit time) vs swap rate delta; exact_lk.static (null vector of the generator, 3^N states)\n"
                    f"# program = fig_appendix.py 1.1; beta1 = beta2 = {A.B0}, alpha = gamma = 1, no Langmuir kinetics\n"
                    "delta,J1_N4,J1_N6\n")
            f.writelines(f"{float(d)!r},{float(j4)!r},{float(j6)!r}\n" for d, j4, j6 in zip(dd, J[4], J[6]))
    with open(EXACT_CSV, encoding="utf-8") as f:
        rr = list(csv.DictReader(l for l in f if not l.startswith("#")))
    return {k: np.array([float(r[c]) for r in rr]) for k, c in (("delta", "delta"), (4, "J1_N4"), (6, "J1_N6"))}


def swap_panel(ax, R, report=False):
    """Static J1 vs delta: exact N = 4, 6, KMC N = 6, 50, jam line delta/4. Returns the N = 50 values and errors."""
    lw, lwk, ms4, ms5 = (0.9, 0.9, 2.5, 3) if report else (1.2, 1, 4, 5)
    X = exact_lines()
    dd = X["delta"]
    for n, c in ((4, COL[0]), (6, COL[1])):
        ax.plot(dd, X[n], color=c, lw=lw, label=f"exact N = {n}")
    st = R["static"]
    m6 = [A.combine([st[k]["J1"] for k in st if k.startswith(f"MT_N6static_d{d}_")]) for d in A.DELTAS_N6]
    ax.plot(A.DELTAS_N6, [m[0] for m in m6], "s", color=COL[1], ms=ms5, label="KMC N = 6")
    m50 = np.array([A.combine([st[k]["J1"] for k in st if k.startswith(f"MT_N50static_d{d}_")]) for d in A.DELTAS_ST])
    ax.plot(A.DELTAS_ST, m50[:, 0], "o-", color=COL[2], ms=ms4, lw=lwk, label=f"KMC N = {A.N}")
    ax.fill_between(A.DELTAS_ST, m50[:, 0] - m50[:, 1], m50[:, 0] + m50[:, 1], color=COL[2], alpha=0.2, lw=0)
    ax.plot(dd, dd / 4, ":", color="0.4", lw=lwk, label="jam: $J_1 = \\delta/4$")
    ax.set_xlabel("swap rate $\\delta$ (units of hop rate)"); ax.set_ylabel("static current $J_1$ (per unit time)")
    return m50


def area_panel(ax, R, **size):
    """One-lobe area vs tau/N for the driven swap rates (saved KMC summaries)."""
    for d, c in zip((*A.DELTAS_DRV, 1.0), COL):
        curve(ax, R.get(f"MT_d{d}", []), "A", f"$\\delta$ = {d}", c, **size)
    ax.set_xscale("log"); ax.set_xlabel("$\\tau/N$ (dimensionless)"); ax.set_ylabel("one-lobe area $A/N^2$")


def swap_report(R):
    fig, ax = plt.subplots(1, 2, figsize=(3.3, 1.6))
    swap_panel(ax[0], R, report=True)
    area_panel(ax[1], R, ms=2, lw=0.9)
    ax[0].set_xlabel("swap rate $\\delta$ (hop rate)"); ax[0].set_ylabel("current $J_1$ (per unit time)")
    ax[0].set_xticks([0, 0.5, 1]); ax[0].set_yticks([0, 0.1, 0.2])
    ax[1].xaxis.set_major_locator(FixedLocator([1, 10])); ax[1].xaxis.set_major_formatter(ScalarFormatter())
    ax[1].xaxis.set_minor_formatter(NullFormatter())
    fig.tight_layout(rect=(0, 0, 1, 0.76), pad=0.3, w_pad=0.8)
    kw = dict(loc="upper center", frameon=False, handletextpad=0.4, labelspacing=0.2, borderaxespad=0.2, borderpad=0)
    mid = [(a.get_position().x0 + a.get_position().x1) / 2 for a in ax]
    fig.legend(*ax[0].get_legend_handles_labels(), bbox_to_anchor=(mid[0] - 0.02, 1), ncol=2, columnspacing=0.6, handlelength=1.1, **kw)
    fig.legend(*ax[1].get_legend_handles_labels(), bbox_to_anchor=(mid[1], 1), ncol=1, **kw)
    return fig


def ap3(R):
    fig, ax = plt.subplots(1, 2, figsize=(9, 3.6))
    m50 = swap_panel(ax[0], R)
    area_panel(ax[1], R)
    ax[0].legend(loc="upper left", bbox_to_anchor=(0, 1.3), ncol=3, frameon=False, fontsize=7)
    ax[1].legend(loc="upper left", bbox_to_anchor=(0, 1.22), ncol=3, frameon=False, fontsize=8)
    save(fig, "AP3_motor_delta.png")
    jr = ", ".join(f"{d}: {m[0] / (d / 4):.2f}" for d, m in zip(A.DELTAS_ST, m50))
    CAP.append(f"AP3: motor transport with slow passing. Left: static J1 vs delta (exact N = 4, 6 lines; KMC N = 6, {A.N}); "
               f"J1/(delta/4) at N = {A.N}: {jr}. Right: one-lobe area vs tau/N for delta = {', '.join(map(str, (*A.DELTAS_DRV, 1.0)))}. "
               f"beta0 = {A.B0}, dbeta = {A.DB}, 2 seeds x 20 blocks; bands = 1 sigma.")


if __name__ == "__main__":
    with open(os.path.join(A.DATA, "results_appendix.pkl"), "rb") as f:
        R = pickle.load(f)
    if "--report" in sys.argv:
        os.makedirs(REPORT_DIR, exist_ok=True)
        with plt.rc_context(REPORT_RC):
            swap_report(R).savefig(os.path.join(REPORT_DIR, "swap_rate.png"), dpi=300)
        sys.exit()
    ap1(R); ap2(R); ap3(R)
    with open(os.path.join(A.DATA, "fig_summary_appendix.txt"), "w", encoding="utf-8", newline="\n") as f:
        f.write("# fig_appendix.py 1.1 captions (from data)\n" + "\n".join(CAP) + "\n")
    print("figures:", len(CAP))
