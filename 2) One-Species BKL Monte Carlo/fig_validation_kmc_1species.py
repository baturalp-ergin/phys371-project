"""
fig_validation_kmc_1species.py -- KMC points on the published exact figures (F1, F2) and the
presentation figures PK1-PK7 and PC1, PC2. Specification: KMC_1SPECIES.md, Part G (F1, F2) and Part H.

Uses tasep1.exe (build.bat), the run/read helpers of test_kmc_1species.py and the exact
solver '-- Plain Codes/tasep1_exact.py'. Existing outputs in data/ with the same name are
reused (same parameters and seed give the same file), so a second call only redraws.
  python fig_validation_kmc_1species.py

Output
  Ref Figures/BE_fig15_ours.png, BE_fig15_check.png     F1, and side by side with BE_fig15.png
  Ref Figures/CMZ_fig2_ours.png, CMZ_fig2_check.png     F2, and next to CMZ_fig2.png
  figures/PK1, PK2, PK4, PK6, PK7 *.png                 BKL presentation figures, PNG at 300 dpi
  ../3) Comparison of BKL and Exact/PC1, PC2, PK3, PK5  comparison slide: KMC vs exact
  (each file is overwritten on every run; no numbered copies)
  data/fig_summary.txt                                  numbers quoted with the figures and
                                                        the caption text of every figure
                                                        ("caption <file>: ...")
All figures (F1, F2, PK1-PK7, PC1, PC2) use the common scientific style PRES_RC: no
title, data = dots, exact = lines, uncertainty = light shaded bands (no error-bar lines),
inward ticks on all four sides with minor ticks, one set of font sizes, short frameless
legend (8 pt), no numbers or text in the plot area (they go to the captions).
"""

import os
import sys

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.ticker import NullFormatter  # noqa: E402
from mpl_toolkits.axes_grid1 import make_axes_locatable  # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import test_kmc_1species as tk  # noqa: E402

EX = tk.EX
REF_DIR = os.path.join(HERE, "Ref Figures")
FIG_DIR = os.path.join(HERE, "figures")
CMP_DIR = os.path.join(HERE, "..", "3) Comparison of BKL and Exact")   # comparison figures
PRES_DPI = 300                                      # Part H: PNG at 300 dpi
N_PRES = 100                                        # lattice size of the presentation figures
GRID_10 = np.round(np.arange(0.05, 0.951, 0.10), 2)  # PK2/PK4 grid, same as the exact PE4
SUMMARY = []
# Same colour per phase as the exact figures PE1/PE2 (fig_validation_1species.py uses the
# default colour cycle in the order LD, HD, MC, coex).
PHASE_COLORS = {"LD": "C0", "HD": "C1", "MC": "C2", "coex": "C3"}
RHO_CMAP = "coolwarm"                                # PE2 colour map for rho_bulk
# Common style of all presentation figures (same dict in fig_validation_1species.py and
# '-- Plain Codes/fig_1species.py'; fig_shock_1species.py uses this one).
PRES_RC = {"font.size": 10, "axes.labelsize": 10, "xtick.labelsize": 9, "ytick.labelsize": 9,
           "legend.fontsize": 8, "legend.frameon": False,
           "xtick.direction": "in", "ytick.direction": "in", "xtick.top": True,
           "ytick.right": True, "xtick.minor.visible": True, "ytick.minor.visible": True,
           "xtick.major.size": 5, "ytick.major.size": 5, "xtick.minor.size": 2.5,
           "ytick.minor.size": 2.5}
BAND_ALPHA = 0.25                                    # light shaded +-1 sigma bands


def note(line):
    """Collect a number quoted with a figure (written to data/fig_summary.txt)."""
    print(line)
    SUMMARY.append(line)


def caption(file, text):
    """Caption text of a presentation figure (numbers that are not drawn in the plot)."""
    note(f"caption {file}: {text}")


def phase_text():
    return ", ".join(f"{p}: alpha = {a:g}, beta = {b:g}" for p, (a, b) in tk.PHASES.items())


def save(fig, path):
    os.makedirs(os.path.dirname(path), exist_ok=True)
    fig.savefig(path, dpi=PRES_DPI, bbox_inches="tight")
    plt.close(fig)
    print(f"wrote {path}")


def side_by_side(ref_png, ours_png, out_png, vertical=False, titles=("reference", "ours")):
    """Check figure: the published image and ours next to each other."""
    imgs = [plt.imread(ref_png), plt.imread(ours_png)]
    shape = (2, 1) if vertical else (1, 2)
    fig, axs = plt.subplots(*shape, figsize=(14, 10) if vertical else (14, 5))
    for ax, img, title in zip(axs, imgs, titles):
        ax.imshow(img)
        ax.set_title(title)
        ax.axis("off")
    save(fig, out_png)


def J_and_err(out):
    return tk.quantity(out, "J_exit")


def z_summary(label, z):
    z = np.asarray(z)
    note(f"{label}: {z.size} points, chi2/dof = {np.mean(z ** 2):.2f}, "
         f"max |z| = {np.max(np.abs(z)):.2f}")


# ---- F1: Blythe & Evans Fig. 15, KMC J(N) on the exact curves ---------------------------

def figure_F1():
    Ns = [2, 5, 10, 20, 50, 100]
    cases = [((1.0, 1 / 3), "k", "HD"), ((1.0, 1.0), "r", "MC")]
    runs = [tk.Run(f"F1_N{N}_b{b:.3f}", N, a, b, 1e4, 1e6, 2000 + 10 * k + j, "--series", 0)
            for k, ((a, b), *_) in enumerate(cases) for j, N in enumerate(Ns)]
    out = tk.execute(runs, True)
    z, emax = [], 0.0
    with plt.rc_context(PRES_RC):
        fig, ax = plt.subplots(figsize=(5.5, 4))
        for k, ((a, b), col, label) in enumerate(cases):
            lZ = EX.log_Z_all(100, a, b)
            N_all = np.arange(2, 101)
            ax.plot(N_all, np.exp(lZ[1:-1] - lZ[2:]), "-", color=col, lw=1.3, label=label)
            J = np.array([J_and_err(out[f"F1_N{N}_b{b:.3f}"]) for N in Ns])
            ax.plot(Ns, J[:, 0], "o", color=col, ms=4, zorder=5)
            z += list((J[:, 0] - [EX.current(N, a, b) for N in Ns]) / J[:, 1])
            emax = max(emax, J[:, 1].max())
        ax.plot([], [], "o", color="0.4", ms=4, label="KMC")
        ax.plot([], [], "-", color="0.4", lw=1.3, label="exact")
        ax.set(xlim=(0, 100), ylim=(0.22, 0.40), xlabel="system size $N$", ylabel="current $J$")
        ax.legend(loc="upper right")
        fig.tight_layout()
        ours = os.path.join(REF_DIR, "BE_fig15_ours.png")
        save(fig, ours)
    side_by_side(os.path.join(REF_DIR, "BE_fig15.png"), ours,
                 os.path.join(REF_DIR, "BE_fig15_check.png"))
    z_summary("F1 KMC vs exact J, N = 2..100, (1,1) and (1,1/3), T = 1e6", z)
    z = np.asarray(z)
    caption("BE_fig15_ours.png", "current J vs system size N, cf. Blythe & Evans Fig. 15: exact "
            "J_N (lines) and KMC at N = 2, 5, 10, 20, 50, 100, T = 1e6 (dots); HD: alpha = 1, "
            f"beta = 1/3; MC: alpha = beta = 1; KMC errors (largest {emax:.1e}) are smaller "
            f"than the dots; chi2/dof = {np.mean(z ** 2):.2f}, max |z| = {np.max(np.abs(z)):.2f}")


# ---- F2: Chou, Mallick & Zia Fig. 2a (L = 10), KMC along two cuts ------------------------

def figure_F2():
    N, s = 10, np.round(np.arange(0.05, 1.001, 0.05), 2)
    cuts = {"beta=1": [(a, 1.0) for a in s], "alpha=beta": [(a, a) for a in s]}
    runs = [tk.Run(f"F2_{c}_{k}", N, a, b, 1e4, 1e6, 2100 + 50 * j + k, "--series", 0)
            for j, (c, pts) in enumerate(cuts.items()) for k, (a, b) in enumerate(pts)]
    out = tk.execute(runs, True)
    g = np.linspace(0, 1, 41)
    A, B = np.meshgrid(g, g, indexing="ij")
    J10 = np.vectorize(lambda a, b: 0.0 if a == 0 or b == 0 else EX.current(N, a, b))(A, B)
    z, emax = [], 0.0
    with plt.rc_context(PRES_RC):
        fig = plt.figure(figsize=(11, 4.5))
        ax3 = fig.add_subplot(1, 2, 1, projection="3d")   # same view as the original (a)
        ax3.plot_surface(A, B, J10, cmap="viridis", vmin=0, vmax=0.3, rstride=1, cstride=1,
                         edgecolor="k", linewidth=0.1, alpha=0.8)
        ax2 = fig.add_subplot(1, 2, 2)
        for (c, pts), col in zip(cuts.items(), ["k", "m"]):
            J = np.array([J_and_err(out[f"F2_{c}_{k}"]) for k in range(len(pts))])
            a, b = np.array(pts).T
            ex = np.array([EX.current(N, *p) for p in pts])
            z += list((J[:, 0] - ex) / J[:, 1])
            emax = max(emax, J[:, 1].max())
            ax3.scatter(a, b, J[:, 0], color=col, s=12, depthshade=False, zorder=10)
            u = np.linspace(0.01, 1, 200)
            exact_line = [EX.current(N, x, 1.0 if c == "beta=1" else x) for x in u]
            lab = r"$\beta=1$" if c == "beta=1" else r"$\alpha=\beta$"
            ax2.plot(u, exact_line, "-", color=col, lw=1, label=lab)
            ax2.plot(a, J[:, 0], "o", color=col, ms=3, zorder=5)
        ax2.plot([], [], "o", color="0.4", ms=3, label="KMC")
        ax2.plot([], [], "-", color="0.4", lw=1, label="exact")
        ax3.view_init(elev=25, azim=-135)
        ax3.set(xlabel=r"$\alpha$", ylabel=r"$\beta$", zlabel="$J$", zlim=(0, 0.3))
        ax3.set_title("(a)", loc="left")
        ax2.set(xlabel=r"$\alpha$", ylabel="current $J$", xlim=(0, 1), ylim=(0, 0.3))
        ax2.set_title("(b)", loc="left")
        ax2.legend(loc="upper left")
        fig.tight_layout()
        ours = os.path.join(REF_DIR, "CMZ_fig2_ours.png")
        save(fig, ours)
    side_by_side(os.path.join(REF_DIR, "CMZ_fig2.png"), ours,
                 os.path.join(REF_DIR, "CMZ_fig2_check.png"), vertical=True)
    z_summary("F2 KMC vs exact J_10 on the cuts beta = 1 and alpha = beta, T = 1e6", z)
    z = np.asarray(z)
    caption("CMZ_fig2_ours.png", "cf. Chou, Mallick & Zia Fig. 2a, L = 10: (a) exact current "
            "surface J(alpha, beta) with KMC points (T = 1e6) on two cuts; (b) the cuts beta = 1 "
            "(alpha varied, black) and alpha = beta (magenta), exact (lines) and KMC (dots, "
            f"alpha = 0.05..1 in steps of 0.05); KMC errors (largest {emax:.1e}) are smaller "
            f"than the dots; chi2/dof = {np.mean(z ** 2):.2f}, max |z| = {np.max(np.abs(z)):.2f}")


# ---- PK1: profiles ------------------------------------------------------------------------

def figure_PK1(steady):
    """KMC counterpart of PE1: same phases, colours, axes and legend; dots (every 2nd site)
    and the +-1 sigma band of every site. The exact lines are drawn only in PC1."""
    i = np.arange(1, N_PRES + 1)
    name = f"PK1_kmc_profiles_N{N_PRES}.png"
    with plt.rc_context(PRES_RC):
        fig, ax = plt.subplots(figsize=(5, 3.8))
        for p, col in PHASE_COLORS.items():
            prof = tk.table(steady[f"K5_N{N_PRES}_{p}"], "profile")
            ax.fill_between(i, prof[:, 1] - prof[:, 2], prof[:, 1] + prof[:, 2], color=col,
                            alpha=BAND_ALPHA, lw=0)
            ax.plot(i[::2], prof[::2, 1], "o", color=col, ms=2.5, label=p)
        ax.set(xlim=(1, N_PRES), ylim=(0, 1), xlabel="site $i$", ylabel=r"$\rho(i)$")
        ax.legend(loc="upper center", ncol=4)                       # empty band above HD
        save(fig, os.path.join(FIG_DIR, name))
    caption(name, f"KMC density profiles, N = {N_PRES}; dots: every 2nd site, shaded band: "
            f"+/- 1 sigma (20-block errors) of every site; {phase_text()}")


# ---- PK2 + PK4: bulk density on the 10 x 10 grid --------------------------------------------

def grid_runs():
    """N = 100 on GRID_10; points on the coexistence line (alpha = beta < 1/2) need long runs
    (Part D): t_warm = 1e5, T = 1e7 there, t_warm = 1e4, T = 1e6 elsewhere."""
    runs = []
    for ia, a in enumerate(GRID_10):
        for ib, b in enumerate(GRID_10):
            coex = a == b and a < 0.5
            runs.append(tk.Run(f"PK2_a{a:.2f}_b{b:.2f}", N_PRES, a, b, 1e5 if coex else 1e4,
                               1e7 if coex else 1e6, 2200 + 10 * ia + ib, "--series", 0))
    return runs


def figures_PK2_PK4():
    out = tk.execute(grid_runs(), True)
    n = len(GRID_10)
    rho, err, rho_ex = np.empty((n, n)), np.empty((n, n)), np.empty((n, n))
    for ia, a in enumerate(GRID_10):
        for ib, b in enumerate(GRID_10):
            rho[ia, ib], err[ia, ib] = tk.quantity(out[f"PK2_a{a:.2f}_b{b:.2f}"], "rho_bulk")
            rho_ex[ia, ib] = EX.bulk_density(EX.density_profile(N_PRES, a, b))
    ext = [0, 1, 0, 1]
    name = f"PK2_kmc_rho_bulk_N{N_PRES}.png"
    with plt.rc_context(PRES_RC):
        fig, ax = plt.subplots(figsize=(5, 4.2))
        im = ax.imshow(rho.T, origin="lower", extent=ext, cmap=RHO_CMAP, vmin=0, vmax=1)
        fig.colorbar(im, ax=ax, label=r"$\rho_{\rm bulk}$")
        draw_boundaries(ax, "k")
        ax.set(xlim=(0, 1), ylim=(0, 1), xlabel=r"$\alpha$", ylabel=r"$\beta$", aspect="equal")
        save(fig, os.path.join(FIG_DIR, name))
    caption(name, f"KMC bulk density (mean of rho_i over the middle third of the lattice), "
            f"N = {N_PRES}, on the 10 x 10 grid alpha, beta = 0.05, 0.15, ..., 0.95; lines: "
            "N -> infinity phase boundaries (solid: first order, dashed: second order)")

    dev = np.abs(rho - rho_ex) / err
    name4 = f"PK4_kmc_rho_bulk_deviation_N{N_PRES}.png"
    with plt.rc_context(PRES_RC):
        fig, ax = plt.subplots(figsize=(5, 4.2))
        im = ax.imshow(dev.T, origin="lower", extent=ext, cmap="magma_r", vmin=0, vmax=4)
        fig.colorbar(im, ax=ax, label=r"$|z|$")
        draw_boundaries(ax, "k")
        ax.set(xlim=(0, 1), ylim=(0, 1), xlabel=r"$\alpha$", ylabel=r"$\beta$", aspect="equal")
        save(fig, os.path.join(FIG_DIR, name4))
    z_summary("PK4 rho_bulk KMC vs exact on the 10x10 grid, N = 100 (|dev|/sigma)",
              (rho - rho_ex) / err)
    note(f"PK4 points with |dev| > 3 sigma: {int(np.sum(dev > 3))} of {dev.size} "
         f"(expected {0.0027 * dev.size:.2f})")
    caption(name4, f"|z| = |rho_KMC - rho_exact|/sigma of the bulk density, N = {N_PRES}, "
            "10 x 10 grid alpha, beta = 0.05, 0.15, ..., 0.95 (colour range 0..4); lines: "
            f"N -> infinity phase boundaries; chi2/dof = {np.mean(dev ** 2):.2f}, "
            f"{int(np.sum(dev > 3))} of {dev.size} points with |z| > 3 "
            f"(expected {0.0027 * dev.size:.2f}); signed version: PC2")
    figure_PC2(rho, err, rho_ex)


def draw_boundaries(ax, col="w"):
    """N -> infinity phase boundaries; black on the PE2-style maps, as in the exact script."""
    lw = (2, 1.2) if col == "k" else (1.5, 1)
    ax.plot([0, 0.5], [0, 0.5], col + "-", lw=lw[0])
    ax.plot([0.5, 0.5], [0.5, 1], col + "--", lw=lw[1])
    ax.plot([0.5, 1], [0.5, 0.5], col + "--", lw=lw[1])


# ---- PC1, PC2: comparison figures (slide "One species: KMC vs exact") ----------------------

def figure_PC1(steady):
    """Exact lines with KMC points on top (same colours as PE1/PK1), and below it the
    deviation of every site in units of its own error bar."""
    i = np.arange(1, N_PRES + 1)
    name = f"PC1_profiles_kmc_vs_exact_N{N_PRES}.png"
    zs = []
    with plt.rc_context(PRES_RC):
        fig, (ax, axr) = plt.subplots(2, 1, figsize=(5, 4.8), sharex=True,
                                      gridspec_kw={"height_ratios": [3, 1.3], "hspace": 0.08})
        for p, col in PHASE_COLORS.items():
            a, b = tk.PHASES[p]
            prof = tk.table(steady[f"K5_N{N_PRES}_{p}"], "profile")
            exact = EX.density_profile(N_PRES, a, b)
            ax.plot(i, exact, "-", color=col, lw=1.2)
            ax.plot([], [], "s", color=col, ms=5, label=p)
            ax.plot(i[1::3], prof[1::3, 1], "o", mfc="white", mec=col, ms=3.2, mew=0.9)
            z = (prof[:, 1] - exact) / prof[:, 2]
            zs.append(z)
            axr.plot(i, z, ".", color=col, ms=2.5)
        ax.plot([], [], "k-", lw=1.2, label="exact")
        ax.plot([], [], "o", mfc="white", mec="k", ms=3.2, label="KMC")
        ax.legend(loc="upper center", ncol=3)                       # empty band above HD
        ax.set(xlim=(1, N_PRES), ylim=(0, 1), ylabel=r"$\rho(i)$")
        axr.axhspan(-3, 3, color="0.9", zorder=0)
        axr.axhline(0, color="k", lw=0.6)
        axr.set(ylim=(-5, 5), yticks=[-3, 0, 3], xlabel="site $i$", ylabel="$z$")
        save(fig, os.path.join(CMP_DIR, name))
    z_summary("PC1 per-site deviation, 4 phases x 100 sites (20-block errors)",
              np.concatenate(zs))
    zc = np.concatenate(zs)
    caption(name, f"KMC (open dots, every 3rd site) and exact density profiles (lines), "
            f"N = {N_PRES}; {phase_text()}; lower panel: z = (rho_KMC - rho_exact)/sigma "
            f"of every site (20-block errors), grey band |z| < 3; {zc.size} sites: "
            f"chi2/dof = {np.mean(zc ** 2):.2f}, max |z| = {np.max(np.abs(zc)):.2f}")


def figure_PC2(rho, err, rho_ex):
    """Signed deviation of rho_bulk on the 10 x 10 grid: a systematic error would show as one
    colour over a region; noise gives a random pattern."""
    z = (rho - rho_ex) / err
    name = f"PC2_rho_bulk_kmc_vs_exact_N{N_PRES}.png"
    with plt.rc_context(PRES_RC):
        fig, (ax, axh) = plt.subplots(1, 2, figsize=(7.2, 3.4),
                                      gridspec_kw={"width_ratios": [1.6, 1], "wspace": 0.55})
        im = ax.imshow(z.T, origin="lower", extent=[0, 1, 0, 1], cmap="RdBu_r", vmin=-3, vmax=3)
        cax = make_axes_locatable(ax).append_axes("right", size="5%", pad=0.08)
        fig.colorbar(im, cax=cax, label="$z$", ticks=[-3, -2, -1, 0, 1, 2, 3])
        draw_boundaries(ax, "k")
        ax.set(xlim=(0, 1), ylim=(0, 1), xlabel=r"$\alpha$", ylabel=r"$\beta$", aspect="equal")
        zb = np.arange(-4, 4.01, 0.5)
        axh.hist(np.clip(z.ravel(), zb[0], zb[-1]), bins=zb, density=True, color="0.8",
                 edgecolor="0.45", lw=0.6)
        u = np.linspace(-4, 4, 400)
        axh.plot(u, np.exp(-u ** 2 / 2) / np.sqrt(2 * np.pi), "k-", lw=1.2)
        axh.set(xlim=(-4, 4), ylim=(0, 0.6), xlabel="$z$", ylabel="probability density")
        axh.set_box_aspect(1)
        save(fig, os.path.join(CMP_DIR, name))
    note(f"PC2 signed deviations: mean = {np.mean(z):+.2f}, std = {np.std(z):.2f} "
         f"(expected 0 and 1), {int(np.sum(z > 0))} of {z.size} positive")
    caption(name, f"signed deviation z = (rho_KMC - rho_exact)/sigma of the bulk density, "
            f"N = {N_PRES}, 10 x 10 grid alpha, beta = 0.05, 0.15, ..., 0.95 (colour range "
            f"fixed to -3..3; lines: N -> infinity phase boundaries); right: histogram of the "
            f"{z.size} z values (bin 0.5) with the standard normal density (line); "
            f"chi2/dof = {np.mean(z ** 2):.2f}, mean = {np.mean(z):+.2f}, "
            f"std = {np.std(z):.2f}, max |z| = {np.max(np.abs(z)):.2f}, "
            f"{int(np.sum(np.abs(z) > 3))} of {z.size} with |z| > 3")


# ---- PK3: KMC current vs exact at the test points ----------------------------------------

PK3_PHASES = ("LD", "MC", "coex")          # HD omitted: J_HD = J_LD (particle-hole symmetry)
PK3_N = (2, 3, 4, 5, 6, 8, 10, 12, 15, 20, 25, 30, 40, 50, 60, 70, 80, 90, 100, 110, 120)


def pk3_runs():
    """One KMC run per (phase, N), run lengths of Part D (coexistence: long runs)."""
    return [tk.Run(f"PK3_{p}_N{N}", N, *tk.PHASES[p], tk.T_WARM[p], tk.T_MEAS[p],
                   2600 + 100 * k + j, "--series", 0)
            for k, p in enumerate(PK3_PHASES) for j, N in enumerate(PK3_N)]


def figure_PK3(steady=None):
    """Current vs system size, in the style of [BE] Fig. 15: exact J_N as lines, KMC as
    dots at 21 system sizes per phase (error bars drawn, smaller than the dots)."""
    out = tk.execute(pk3_runs(), True)
    Ns = np.arange(2, 121)
    name = "PK3_kmc_current_vs_N.png"
    zs, rel = [], []
    with plt.rc_context(PRES_RC):
        fig, ax = plt.subplots(figsize=(5, 3.8))
        for p in PK3_PHASES:
            a, b = tk.PHASES[p]
            col = PHASE_COLORS[p]
            label = p + (" (= HD)" if p == "LD" else "")
            ax.plot(Ns, [EX.current(N, a, b) for N in Ns], "-", color=col, lw=1.2, label=label)
            J = np.array([J_and_err(out[f"PK3_{p}_N{N}"]) for N in PK3_N])
            ax.plot(PK3_N, J[:, 0], "o", color=col, ms=3.5, zorder=5)
            zs += [(j - EX.current(N, a, b)) / e for N, (j, e) in zip(PK3_N, J)]
            rel.append(np.max(J[:, 1]))
        for Jinf in (0.25, 0.16):
            ax.axhline(Jinf, color="0.6", ls=":", lw=0.9, zorder=0)
        ax.plot([], [], "o", color="k", ms=3.5, label="KMC")
        ax.plot([], [], "-", color="k", lw=1.2, label="exact")
        ax.plot([], [], ":", color="0.6", lw=0.9, label=r"$N\to\infty$")
        ax.set(xlim=(0, 122), ylim=(0.10, 0.36), xlabel="system size $N$", ylabel="current $J$")
        ax.legend(loc="upper right")
        save(fig, os.path.join(CMP_DIR, name))
    z_summary("PK3 J_KMC vs exact J_N, 3 phases x 21 sizes", zs)
    zs = np.asarray(zs)
    caption(name, "current J vs system size N: KMC (dots) and exact J_N (lines); "
            + ", ".join(f"{p}: alpha = {tk.PHASES[p][0]:g}, beta = {tk.PHASES[p][1]:g}"
                        for p in PK3_PHASES)
            + " (HD omitted: J_HD = J_LD by particle-hole symmetry); dotted: N -> infinity "
            "limits J = 1/4 (MC) and alpha(1 - alpha) = 0.16 (LD, coex); KMC errors "
            f"(largest {max(rel):.1e}) are smaller than the dots; {zs.size} points: "
            f"chi2/dof = {np.mean(zs ** 2):.2f}, max |z| = {np.max(np.abs(zs)):.2f}")


def sci_ticks(ax):
    """Inward ticks on all four sides, with minor ticks (journal style)."""
    ax.minorticks_on()
    ax.tick_params(which="both", direction="in", top=True, right=True)
    ax.tick_params(which="major", length=5)
    ax.tick_params(which="minor", length=2.5)


# ---- PK5: error of J vs run length (data of test K10) -------------------------------------

def figure_PK5():
    """Statistical error of J vs measuring time at the MC point, linear axes: rms deviation
    from the exact J over n = 20 seeds (dots) and the central-limit law c/sqrt(T) (line).
    The shaded band is the scatter expected for an rms of 20 runs, +-1/sqrt(2n) = +-16 %."""
    n_seeds = 20
    a, b = tk.PHASES["MC"]
    T = 1e5 * np.array([0.1, 0.2, 0.3, 0.5, 0.75, 1, 1.5, 2, 3, 4, 5, 6, 7, 8, 9, 10])
    runs = [tk.Run(f"PK5_T{t:.0f}_s{k}", N_PRES, a, b, tk.T_WARM["MC"], t,
                   3000 + 100 * j + k, "--series", 0)
            for j, t in enumerate(T) for k in range(n_seeds)]   # evenly spread on a linear T axis
    out = tk.execute(runs, True)
    J_ex = EX.current(N_PRES, a, b)
    rms = np.array([np.sqrt(np.mean([(J_and_err(out[f"PK5_T{t:.0f}_s{k}"])[0] - J_ex) ** 2
                                     for k in range(n_seeds)])) for t in T])
    rel = 1 / np.sqrt(2 * n_seeds)
    sig = rel * rms
    x, w = T ** -0.5, 1 / sig ** 2
    c = np.sum(w * x * rms) / np.sum(w * x * x)          # one-parameter fit, error = c/sqrt(T)
    dc = 1 / np.sqrt(np.sum(w * x * x))
    chi2 = np.sum(w * (rms - c * x) ** 2)
    name = "PK5_kmc_J_error_vs_T.png"
    with plt.rc_context(PRES_RC):
        fig, ax = plt.subplots(figsize=(5, 3.8))
        Tf = np.linspace(5e3, 1.05e6, 600)
        yf = 1e3 * c / np.sqrt(Tf)
        ax.fill_between(Tf / 1e5, yf * (1 - rel), yf * (1 + rel), color="0.78", alpha=0.6,
                        lw=0, label="expected scatter")
        ax.plot(Tf / 1e5, yf, "k-", lw=1.2, label=r"fit $c/\sqrt{T}$")
        for sgn in (-1, 1):                             # thin edges make the band readable
            ax.plot(Tf / 1e5, yf * (1 + sgn * rel), color="0.55", lw=0.6)
        ax.plot(T / 1e5, 1e3 * rms, "o", color=PHASE_COLORS["MC"], ms=3.5, zorder=5,
                label="KMC")
        ax.set(xlim=(0, 10.5), ylim=(0, None),
               xlabel=r"measuring time $T$ ($10^5$/hop rate)", ylabel=r"error of $J$ ($10^{-3}$)")
        ax.legend(loc="upper right")
        save(fig, os.path.join(CMP_DIR, name))
    note(f"PK5 fit error = c/sqrt(T): c = {c:.4f} +/- {dc:.4f}, chi2 = {chi2:.1f} "
         f"for {len(T) - 1} dof")
    caption(name, f"statistical error of J vs measuring time T at the MC point (alpha = beta = "
            f"{a:g}), N = {N_PRES}: dots = rms of J - J_exact over {n_seeds} seeds; line = "
            f"one-parameter fit c/sqrt(T), c = {c:.3f} +/- {dc:.3f} (chi2 = {chi2:.1f} for "
            f"{len(T) - 1} dof); shaded band = scatter expected for an rms of {n_seeds} runs, "
            f"+/- 1/sqrt(2n) = +/- {100 * rel:.0f} %")


# ---- PK6: autocorrelation of n(t) and the block-averaging plateau ------------------------

def figure_PK6():
    """N = 100, one point per phase: (a) C(s)/C(0) of n(t); (b) error of the mean of n vs
    block length (pairwise re-binning of 2560 blocks), dashed: sqrt(2 tau_int Var(n)/T)."""
    runs = [tk.Run(f"PK6_{p}", N_PRES, *tk.PHASES[p], 1e4, 1e6, 2400 + k, "--blocks", 2560,
                   "--series", 100000) for k, p in enumerate(["LD", "HD", "MC"])]
    a, b = tk.PHASES["coex"]
    runs.append(tk.Run("K12_coex_plateau", N_PRES, a, b, 1e5, 1e7, 1299, "--blocks", 2560,
                       "--series", 100000))           # same run as in test K12
    out = tk.execute(runs, True)
    name = f"PK6_kmc_autocorr_blocking_N{N_PRES}.png"
    taus = []
    with plt.rc_context(PRES_RC):
        fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(9.5, 3.8))
        for rname, p in [("PK6_LD", "LD"), ("PK6_HD", "HD"), ("PK6_MC", "MC"),
                         ("K12_coex_plateau", "coex")]:
            o, col = out[rname], PHASE_COLORS[p]
            ser, blk = tk.table(o, "series"), tk.table(o, "blocks")
            T = float(o["header"]["T"])
            dt = ser[1, 0] - ser[0, 0]
            tau = tk.sokal_tau(ser[:, 1])[0] * dt
            y = ser[:, 1] - ser[:, 1].mean()
            f = np.fft.rfft(y, 2 * y.size)
            c = np.fft.irfft(f * np.conj(f))[:y.size]
            c /= c[0]
            s = dt * np.arange(c.size)
            keep = s <= 6 * tau
            ax1.plot(s[keep] / tau, c[keep], "o", color=col, ms=1.8, label=p)
            pl = tk.plateau(blk[:, 6], T)             # error of n_mean vs block length
            ax2.loglog(pl[:, 0], pl[:, 2], "o", color=col, ms=3, label=p)
            e_tau = np.sqrt(2 * tau * ser[:, 1].var() / T)
            ax2.axhline(e_tau, color=col, ls="--", lw=0.8)
            taus.append(f"{p} {tau:.3g}")
            note(f"PK6 {p}: tau_int(n) = {tau:.4g} (Sokal, series dt = {dt:g}); block error at "
                 f"B = 20: {pl[pl[:, 1] == 20, 2][0]:.3g}; sqrt(2 tau Var(n)/T) = {e_tau:.3g}")
        ax1.axhline(0, color="k", lw=0.5)
        ax1.set(xlabel=r"$s/\tau_{\rm int}$", ylabel=r"$C(s)/C(0)$")
        ax1.set_title("(a)", loc="left")
        ax1.legend(loc="upper right")
        ax2.set(xlabel="block length (1/hop rate)", ylabel=r"error of $\bar n$")
        ax2.yaxis.set_minor_formatter(NullFormatter())    # no labels on minor log ticks
        ax2.set_title("(b)", loc="left")
        ax2.legend(loc="lower right")
        fig.tight_layout()
        save(fig, os.path.join(FIG_DIR, name))
    caption(name, f"N = {N_PRES}, one point per phase ({phase_text()}): (a) autocorrelation "
            "C(s)/C(0) of the particle number n(t) vs lag s in units of tau_int (dots); "
            "tau_int (Sokal, 1/hop rate): " + ", ".join(taus) + "; (b) error of the mean of n "
            "vs block length from pairwise re-binning of 2560 blocks (dots); dashed: "
            "sqrt(2 tau_int Var(n)/T) (approximate theory)")


# ---- PK7: BKL vs the rejection-based scheme ----------------------------------------------

def figure_PK7():
    """LD point, N = 100; t_warm = 2.5e3 = 10 N/|beta - alpha| for both methods. x: CPU time
    of a whole run (clock(), includes the warm-up); y: rms of J - J_exact over 10 seeds."""
    a, b = tk.PHASES["LD"]
    Ts = 10.0 ** np.arange(4.0, 6.01, 0.5)
    J_ex = EX.current(N_PRES, a, b)
    name = "PK7_bkl_vs_naive.png"
    lines = []
    with plt.rc_context(PRES_RC):
        fig, ax = plt.subplots(figsize=(4.8, 3.8))
        for k, method in enumerate(["bkl", "naive"]):
            runs = [tk.Run(f"PK7_{method}_T{T:.0f}_s{s}", N_PRES, a, b, 2.5e3, T,
                           2500 + 1000 * k + 20 * j + s, "--method", method, "--series", 0)
                    for j, T in enumerate(Ts) for s in range(10)]
            out = tk.execute(runs, True)
            cpu, rms = [], []
            for T in Ts:
                os_ = [out[f"PK7_{method}_T{T:.0f}_s{s}"] for s in range(10)]
                cpu.append(np.mean([tk.stat(o, "cpu_seconds") for o in os_]))
                rms.append(np.sqrt(np.mean([(J_and_err(o)[0] - J_ex) ** 2 for o in os_])))
            ax.loglog(cpu, rms, "o", color=f"C{k}", ms=4,
                      label="BKL" if method == "bkl" else "rejection-based")
            note(f"PK7 {method}: T = 1e6: CPU {cpu[-1]:.3g} s per run, rms(J - J_exact) = "
                 f"{rms[-1]:.3g}")
            lines.append(f"{method}: CPU {cpu[-1]:.3g} s per run and rms {rms[-1]:.3g} at T = 1e6")
        ax.set(xlabel="CPU time per run (s)", ylabel=r"rms of $J-J_{\rm exact}$")
        ax.xaxis.set_minor_formatter(NullFormatter())     # no labels on minor log ticks
        ax.yaxis.set_minor_formatter(NullFormatter())
        ax.legend(loc="upper right")
        save(fig, os.path.join(FIG_DIR, name))
    caption(name, f"BKL vs the rejection-based scheme (uniformization) at LD (alpha = {a:g}, "
            f"beta = {b:g}), N = {N_PRES}: rms of J - J_exact over 10 seeds vs mean CPU time "
            "per run (whole run incl. warm-up t_warm = 2.5e3), T = 1e4..1e6 in 5 log steps "
            "(dots); " + "; ".join(lines))


def main():
    os.makedirs(tk.DATA, exist_ok=True)
    figure_F1()
    figure_F2()
    steady = tk.execute(tk.steady_runs(), True)          # the K5 runs: PK1, PC1
    figure_PK1(steady)
    figure_PC1(steady)
    figures_PK2_PK4()
    figure_PK3()
    figure_PK5()
    figure_PK6()
    figure_PK7()
    with open(os.path.join(tk.DATA, "fig_summary.txt"), "w") as f:
        f.write("\n".join(SUMMARY) + "\n")


if __name__ == "__main__":
    main()