"""
fig_validation_1species.py -- published figures (Part D) and presentation data (Part E)
for the one-species exact solution. Specification: EXACT_1SPECIES.md, Parts D and E.

Uses the solver tasep1_exact.py in the same folder.
  python fig_validation_1species.py

Output
  Ref Figures/BE_fig15_ours.pdf            F1  J vs N, next to BE_fig15.png
  Ref Figures/CMZ_fig2_ours.pdf            F2+F3  J_10 surface, J_inf surface, phase diagram
  Ref Figures/phase_diagram_F4_ours.pdf    F4  LD / HD / MC phase diagram
  figures/PE1_exact_profiles_N100.png      PE1 (+ data/PE1_exact_profiles_N100.csv)
  figures/PE2_exact_rho_bulk_N100.png      PE2 (+ data/PE2_exact_rho_bulk_N100_19x19.csv)

Figure format (EXACT_1SPECIES.md, Part E): the presentation/report figures (PE series) are
written as PNG at PRES_DPI dots per inch, because the report is assembled in Overleaf from
image files. The published-figure reproductions (F1-F4) stay as PDF: they are validation
material and are compared side by side with the reference images, not put in the report.
  data/PE3_exact_current_test_points.csv   PE3
  data/PE4_exact_rho_bulk_N100_10x10.csv   PE4
  data/fig_summary_exact.txt               caption text of all figures ("caption <file>: ...")

All figures (F1-F4, PE1, PE2) use the common scientific style PRES_RC (same dict as in
'2) One-Species BKL Monte Carlo/fig_validation_kmc_1species.py'): no title, inward ticks on
all four sides with minor ticks, one set of font sizes, short frameless legend (8 pt), no
numbers or text in the plot area (they go to the captions).
"""

import os
import sys

import numpy as np
import matplotlib.pyplot as plt

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import tasep1_exact as ex  # noqa: E402

REF_DIR = os.path.join(HERE, "Ref Figures")
FIG_DIR = os.path.join(HERE, "figures")
DATA_DIR = ex.DATA_DIR
SCRIPT = "fig_validation_1species.py"

PRES_EXT = "png"                                    # presentation figures: raster, for Overleaf
PRES_DPI = 300                                      # 300 dpi; change both here, nowhere else
N_PRES = 100                                        # lattice size of the presentation figures
GRID_19 = np.round(np.arange(0.05, 0.951, 0.05), 2)  # PE2 grid: 0.05, 0.10, ..., 0.95
GRID_10 = np.round(np.arange(0.05, 0.951, 0.10), 2)  # PE4 / KMC grid: 0.05, 0.15, ..., 0.95
PRES_RC = {"font.size": 10, "axes.labelsize": 10, "xtick.labelsize": 9, "ytick.labelsize": 9,
           "legend.fontsize": 8, "legend.frameon": False,
           "xtick.direction": "in", "ytick.direction": "in", "xtick.top": True,
           "ytick.right": True, "xtick.minor.visible": True, "ytick.minor.visible": True,
           "xtick.major.size": 5, "ytick.major.size": 5, "xtick.minor.size": 2.5,
           "ytick.minor.size": 2.5}
SUMMARY = []                                        # caption lines -> data/fig_summary_exact.txt


def caption(file, text):
    print(f"caption {file}: {text}")
    SUMMARY.append(f"caption {file}: {text}")


def save(fig, path, dpi=PRES_DPI):
    """Write one figure. dpi matters for the raster (PNG) presentation figures; for the
    vector PDF validation figures it only affects embedded raster elements."""
    os.makedirs(os.path.dirname(path), exist_ok=True)
    fig.savefig(path, dpi=dpi, bbox_inches="tight")
    plt.close(fig)
    print(f"wrote {path}")


def J_safe(N, a, b):
    """Exact J_N; the limits alpha = 0 or beta = 0 (no entry or no exit) give J = 0."""
    return 0.0 if a == 0 or b == 0 else ex.current(N, a, b)


def draw_phase_boundaries(ax, **kw):
    """N -> infinity boundaries (table A.4): alpha = beta < 1/2, alpha = 1/2, beta = 1/2."""
    ax.plot([0, 0.5], [0, 0.5], "k-", lw=2, **kw)          # coexistence line (first order)
    ax.plot([0.5, 0.5], [0.5, 1], "k--", lw=1.2, **kw)     # LD | MC (second order)
    ax.plot([0.5, 1], [0.5, 0.5], "k--", lw=1.2, **kw)     # HD | MC (second order)


# ---- F1: [BE] Fig. 15 -------------------------------------------------------------------

def figure_F1():
    """Exact J_N from N = 2, solid lines (black: alpha = 1, beta = 1/3, HD; red: alpha = beta
    = 1, MC), as in [BE] Fig. 15 but in the common style (solid = exact)."""
    N = np.arange(2, 101)
    name = "BE_fig15_ours.pdf"
    with plt.rc_context(PRES_RC):
        fig, ax = plt.subplots(figsize=(5.5, 4))
        for (a, b), J_inf, col, label in [((1.0, 1 / 3), 2 / 9, "k", "HD"),
                                          ((1.0, 1.0), 0.25, "r", "MC")]:
            lZ = ex.log_Z_all(100, a, b)
            J = np.exp(lZ[1:-1] - lZ[2:])                   # J_N = Z_{N-1}/Z_N, N = 2..100
            ax.plot(N, J, "-", color=col, lw=1.3, label=label)
            print(f"F1 ({a:g},{b:.4g}): J(2) = {J[0]:.4f}, J(100) = {J[-1]:.5f}, "
                  f"J_inf = {J_inf:.5f}")
        ax.set(xlim=(0, 100), ylim=(0.22, 0.40), xlabel="system size $N$", ylabel="current $J$")
        ax.legend(loc="upper right")
        fig.tight_layout()
        save(fig, os.path.join(REF_DIR, name))
    caption(name, "exact current J_N vs system size N (lines), cf. Blythe & Evans Fig. 15; "
            "HD: alpha = 1, beta = 1/3 (J_inf = 2/9); MC: alpha = beta = 1 (J_inf = 1/4)")


# ---- F2 + F3: [CMZ] Fig. 2 --------------------------------------------------------------

def figure_F2_F3():
    g = np.linspace(0, 1, 41)
    A, B = np.meshgrid(g, g, indexing="ij")
    J10 = np.vectorize(lambda a, b: J_safe(10, a, b))(A, B)
    Jinf = np.vectorize(lambda a, b: ex.large_N_limits(a, b)[0] if a > 0 and b > 0 else 0.0)(A, B)
    print(f"F2 max J_10 = {J10.max():.4f} at alpha = beta = 1 (J_10(1,1) = {J_safe(10, 1, 1):.4f})")
    name = "CMZ_fig2_ours.pdf"
    # Same view as the original: origin in front, alpha to the right, beta to the left; viridis map (the original uses jet).
    with plt.rc_context(PRES_RC):
        fig = plt.figure(figsize=(14, 4.5))
        for k, (Z, lab) in enumerate([(J10, "(a)"), (Jinf, "(b)")]):
            ax = fig.add_subplot(1, 3, k + 1, projection="3d")
            ax.plot_surface(A, B, Z, cmap="viridis", vmin=0, vmax=0.3, rstride=1, cstride=1,
                            edgecolor="k", linewidth=0.1)
            ax.view_init(elev=25, azim=-135)
            ax.set_box_aspect(None, zoom=0.85)      # leaves room for the J label
            ax.set(xlabel=r"$\alpha$", ylabel=r"$\beta$", zlabel="$J$", zlim=(0, 0.3))
            ax.set_title(lab, loc="left")
        # (b): bold lines on the phase boundaries, as in the original
        s = np.linspace(0, 0.5, 50)
        u = np.linspace(0.5, 1, 50)
        ax.plot(s, s, s * (1 - s), "k-", lw=2.5, zorder=10)              # alpha = beta < 1/2
        ax.plot(0.5 + 0 * u, u, 0.25 + 0 * u, "k-", lw=2.5, zorder=10)   # alpha = 1/2
        ax.plot(u, 0.5 + 0 * u, 0.25 + 0 * u, "k-", lw=2.5, zorder=10)   # beta = 1/2
        # (c): phase diagram sketch, region names only (formulas in the caption)
        ax = fig.add_subplot(1, 3, 3)
        ax.plot([0, 0.5], [0, 0.5], "k-", [0.5, 0.5], [0.5, 1], "k-", [0.5, 1], [0.5, 0.5],
                "k-", lw=1.2)
        for x, y, t in [(0.25, 0.75, "LD"), (0.72, 0.25, "HD"), (0.75, 0.75, "MC")]:
            ax.text(x, y, t, ha="center", va="center")
        ax.set(xlim=(0, 1), ylim=(0, 1), xticks=[0.5], yticks=[0.5], xticklabels=["1/2"],
               yticklabels=["1/2"], xlabel=r"$\alpha$", ylabel=r"$\beta$", aspect="equal")
        ax.minorticks_off()
        ax.set_title("(c)", loc="left")
        fig.tight_layout()
        save(fig, os.path.join(REF_DIR, name))
    caption(name, "cf. Chou, Mallick & Zia Fig. 2: (a) exact current J of the open TASEP with "
            "L = 10 sites over alpha, beta in [0, 1]; (b) L -> infinity limit with the phase "
            "boundaries (bold); (c) phase diagram: LD rho = alpha, J = alpha(1 - alpha); "
            "HD rho = 1 - beta, J = beta(1 - beta); MC rho = 1/2, J = 1/4")


# ---- F4: phase diagram ([DEHP] Fig. 1, [BE] Fig. 5) -------------------------------------

def figure_F4():
    name = "phase_diagram_F4_ours.pdf"
    with plt.rc_context(PRES_RC):
        fig, ax = plt.subplots(figsize=(4.2, 4.2))
        ax.fill([0, 0.5, 0.5, 0], [0, 0.5, 1, 1], color="tab:blue", alpha=0.2)     # LD
        ax.fill([0, 1, 1, 0.5], [0, 0, 0.5, 0.5], color="tab:red", alpha=0.2)      # HD
        ax.fill([0.5, 1, 1, 0.5], [0.5, 0.5, 1, 1], color="tab:green", alpha=0.2)  # MC
        draw_phase_boundaries(ax)
        for x, y, t in [(0.22, 0.72, "LD"), (0.72, 0.22, "HD"), (0.75, 0.75, "MC")]:
            ax.text(x, y, t, ha="center", va="center")
        ax.set(xlim=(0, 1), ylim=(0, 1), xlabel=r"$\alpha$", ylabel=r"$\beta$", aspect="equal")
        save(fig, os.path.join(REF_DIR, name))
    caption(name, "phase diagram of the open TASEP for N -> infinity: LD rho = alpha, "
            "HD rho = 1 - beta, MC rho = 1/2; solid line: coexistence line alpha = beta < 1/2 "
            "(first order); dashed: alpha = 1/2 and beta = 1/2 (second order)")


# ---- PE1: exact profiles, N = 100 -------------------------------------------------------

def figure_PE1():
    i = np.arange(1, N_PRES + 1)
    profiles = {p: ex.density_profile(N_PRES, *ex.PHASE_POINTS[p]) for p in ex.PHASE_POINTS}
    name = f"PE1_exact_profiles_N{N_PRES}.{PRES_EXT}"
    with plt.rc_context(PRES_RC):
        fig, ax = plt.subplots(figsize=(5, 3.8))
        for p, rho in profiles.items():
            ax.plot(i, rho, label=p)
        ax.set(xlim=(1, N_PRES), ylim=(0, 1), xlabel="site $i$", ylabel=r"$\rho(i)$")
        ax.legend(loc="upper center", ncol=4)                       # empty band above HD
        save(fig, os.path.join(FIG_DIR, name))
    caption(name, f"exact density profiles (lines), N = {N_PRES}; " + ", ".join(
        f"{p}: alpha = {a:g}, beta = {b:g}" for p, (a, b) in ex.PHASE_POINTS.items()))
    ex.write_csv(os.path.join(DATA_DIR, f"PE1_exact_profiles_N{N_PRES}.csv"),
                 [f"script: {SCRIPT}", "method: Part A closed forms in log space",
                  f"N = {N_PRES}"] + [f"{p}: alpha = {a!r}, beta = {b!r}"
                                      for p, (a, b) in ex.PHASE_POINTS.items()],
                 ["i"] + [f"rho_{p}" for p in profiles],
                 [list(i)] + [list(r) for r in profiles.values()])


# ---- PE2 / PE4: bulk density on a grid --------------------------------------------------

def bulk_grid(grid, N):
    """rho_bulk and J on grid x grid (alpha index first)."""
    rho_b = np.empty((len(grid), len(grid)))
    J = np.empty_like(rho_b)
    for ia, a in enumerate(grid):
        for ib, b in enumerate(grid):
            lZ = ex.log_Z_all(N, a, b)
            rho_b[ia, ib] = ex.bulk_density(ex.density_profile(N, a, b, lZ))
            J[ia, ib] = ex.current(N, a, b, lZ)
    return rho_b, J


def write_grid_csv(path, grid, N, rho_b, J, label):
    s = ex.bulk_sites(N)
    A, B = np.meshgrid(grid, grid, indexing="ij")
    ex.write_csv(path, [f"script: {SCRIPT}", f"figure: {label}",
                        "method: Part A closed forms in log space", f"N = {N}",
                        f"grid (alpha and beta) = {', '.join(f'{x:g}' for x in grid)}",
                        f"rho_bulk = mean of rho_i over sites {s[0]}..{s[-1]} "
                        "(ceil(N/3)..floor(2N/3))"],
                 ["alpha", "beta", "rho_bulk", "J"],
                 [list(A.ravel()), list(B.ravel()), list(rho_b.ravel()), list(J.ravel())])
    print(f"wrote {path}")


def figure_PE2():
    rho_b, J = bulk_grid(GRID_19, N_PRES)
    write_grid_csv(os.path.join(DATA_DIR, f"PE2_exact_rho_bulk_N{N_PRES}_19x19.csv"),
                   GRID_19, N_PRES, rho_b, J, "PE2")
    edges = np.concatenate([GRID_19 - 0.025, [GRID_19[-1] + 0.025]])
    name = f"PE2_exact_rho_bulk_N{N_PRES}.{PRES_EXT}"
    with plt.rc_context(PRES_RC):
        fig, ax = plt.subplots(figsize=(5, 4.2))
        m = ax.pcolormesh(edges, edges, rho_b.T, cmap="coolwarm", vmin=0, vmax=1)  # x = alpha
        fig.colorbar(m, ax=ax, label=r"$\rho_{\rm bulk}$")
        draw_phase_boundaries(ax)
        ax.set(xlim=(0, 1), ylim=(0, 1), xlabel=r"$\alpha$", ylabel=r"$\beta$", aspect="equal")
        save(fig, os.path.join(FIG_DIR, name))
    caption(name, f"exact bulk density (mean of rho_i over the middle third of the lattice), "
            f"N = {N_PRES}, on the 19 x 19 grid alpha, beta = 0.05, 0.10, ..., 0.95; lines: "
            "N -> infinity phase boundaries (solid: first order, dashed: second order)")


def data_PE4():
    rho_b, J = bulk_grid(GRID_10, N_PRES)
    write_grid_csv(os.path.join(DATA_DIR, f"PE4_exact_rho_bulk_N{N_PRES}_10x10.csv"),
                   GRID_10, N_PRES, rho_b, J, "PE4 (KMC comparison grid)")


# ---- PE3: exact current at the KMC test points ------------------------------------------

def data_PE3():
    rows = []
    for p, (a, b) in ex.PHASE_POINTS.items():                     # PE1 / K5 points
        rows += [(p, N, a, b) for N in (1, 10, 50, 100)]
    for a, b, p in [(1.0, 1.0, "F1_MC"), (1.0, 1 / 3, "F1_HD")]:  # F1 points
        rows += [(p, N, a, b) for N in (2, 5, 10, 20, 50, 100)]
    for a, b, p in [(0.3, 0.7, "K7_a+b=1"), (0.5, 0.5, "K7_a=b=1/2")]:  # K7 special points
        rows += [(p, N, a, b) for N in (1, 10, 50, 100)]
    J, rb = [], []
    for _, N, a, b in rows:
        lZ = ex.log_Z_all(N, a, b)
        J.append(ex.current(N, a, b, lZ))
        rb.append(ex.bulk_density(ex.density_profile(N, a, b, lZ)))
    path = os.path.join(DATA_DIR, "PE3_exact_current_test_points.csv")
    ex.write_csv(path, [f"script: {SCRIPT}", "figure: PE3",
                        "method: Part A closed forms in log space",
                        "rho_bulk = mean of rho_i over sites ceil(N/3)..floor(2N/3) (all sites if N<3)"],
                 ["point", "N", "alpha", "beta", "J", "rho_bulk"],
                 [[r[0] for r in rows], [r[1] for r in rows], [r[2] for r in rows],
                  [r[3] for r in rows], J, rb])
    print(f"wrote {path}")


if __name__ == "__main__":
    figure_F1()
    figure_F2_F3()
    figure_F4()
    figure_PE1()
    figure_PE2()
    data_PE3()
    data_PE4()
    path = os.path.join(DATA_DIR, "fig_summary_exact.txt")
    with open(path, "w") as f:
        f.write("\n".join(SUMMARY) + "\n")
    print(f"wrote {path}")
