"""
fig_validation_kmc_2species.py -- presentation figures of the two-species KMC stage.

Specification: KMC_2SPECIES.md, Part I (TK1, TK2, TK3, TC1, TC2; TC3-TC6 added on request),
with the figure standard of EXACT_2SPECIES.md G.0. Uses tasep2(.exe) (build.bat), the run/read
helpers of test_kmc_2species.py and the stage 5 exact results (data/TE3_exact_P_N6_b0.275.csv,
data/E4_floquet_N6_db0.100.csv, data/F8_binder_scan.csv, tasep2_exact.py). Existing outputs in data/ with the same
name are reused (same parameters and seed give the same file), so a second call only redraws.
  python fig_validation_kmc_2species.py

Output (each file is overwritten on every run; no numbered copies)
  figures/TK1_kmc_profiles_N6_N8.png         rho1(i), rho2(i): BKL dots, +/-1 sigma band, exact lines
  figures/TK2_kmc_p_n1n2_N6.png              BKL p(n1, n2) at N = 6, highest-probability regions
  figures/TK3_kmc_p_n1n2_N6_N200.png         the N = 6 panel of TK2 beside N = 200
  ../7) Comparison of BKL and Exact (Two Species)/TC1_kmc_vs_exact_P_c_N6.png
                                             P_BKL(c) against P_exact(c), all 729 states
  ../7) Comparison of BKL and Exact (Two Species)/TC2_kmc_vs_exact_n_t_N6_tau30.png
                                             <n1>(t), <n2>(t) over one period: BKL on TE4
  ../7) Comparison of BKL and Exact (Two Species)/TC3_kmc_rel_rms_error_vs_run_length_N6.png
                                             relative rms error vs run length (B12 runs)
  ../7) Comparison of BKL and Exact (Two Species)/TC4_kmc_vs_exact_profiles_N6_N8.png
                                             TK1 profiles at full slide width
  ../7) Comparison of BKL and Exact (Two Species)/TC5_kmc_vs_exact_J1_vs_beta_N6-10.png
                                             J1 vs beta, N = 6, 8, 10, with the alpha2 = 0 limit
  ../7) Comparison of BKL and Exact (Two Species)/TC6_kmc_vs_exact_binder_ref_N10.png
                                             U_N - U_10 vs beta, N = 6..9; BKL on N = 6
  data/TC1_kmc_P_N6_b0.275.csv               data behind TC1 (tracked, like TE3)
  data/TK3_kmc_p_n1n2_N200_b0.275.csv        data behind the N = 200 panel of TK3 (tracked)
  data/TC3_kmc_rms_error_vs_run_length_N6.csv  data behind TC3 (tracked); built from the 200
                                             B12 runs of test_kmc_2species.py when missing
  data/TC5_exact_J1_vs_beta.csv              exact J1 lines of TC5, two species and alpha2 = 0
                                             (tracked; ~5 min on 4 cores when missing)
  data/TC5_kmc_J1_vs_beta.csv                BKL J1 at 30 points (tracked; 30 runs, T = 1e7)
  data/TC6_kmc_binder_ref_N10.csv            BKL U_6 - U_10 at 11 beta (tracked; 440 runs,
                                             T = 5e6 each, ~3 min on 4 cores)
  data/fig_summary_2species.txt              caption line of every figure ("caption <file>: ...")

Style PRES_RC of stage 5: no title, data = dots, exact = lines, uncertainty = light shaded
bands (no error-bar lines or caps), inward ticks on all four sides with minor ticks, short
frameless legend (8 pt) outside the plot area, no numbers or text inside the plot area (they go
to the captions). Run in the cloud or a python.org install, not in Spyder (project rules section 3).
"""

import os
import sys

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import matplotlib.patheffects  # noqa: E402
import matplotlib.ticker  # noqa: E402
from scipy.ndimage import gaussian_filter  # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import test_kmc_2species as tk  # noqa: E402

EX = tk.EX
FIG_DIR = os.path.join(HERE, "figures")
CMP_DIR = os.path.join(HERE, "..", "7) Comparison of BKL and Exact (Two Species)")
SCRIPT = "fig_validation_kmc_2species.py"
B0 = tk.B0
PRES_DPI = 300
PRES_RC = {"font.size": 10, "axes.labelsize": 10, "xtick.labelsize": 9, "ytick.labelsize": 9,
           "legend.fontsize": 8, "legend.frameon": False,
           "xtick.direction": "in", "ytick.direction": "in", "xtick.top": True,
           "ytick.right": True, "xtick.minor.visible": True, "ytick.minor.visible": True,
           "xtick.major.size": 5, "ytick.major.size": 5, "xtick.minor.size": 2.5,
           "ytick.minor.size": 2.5}
HDR = ((0.75, 1.2, "--"), (0.25, 1.8, "-"))   # mass, line width, style: KMC_2SPECIES Part I
SMOOTH_N200 = 1.5       # Gaussian sigma (cells) of the p used to SELECT the N = 200 regions
C1, C2 = plt.cm.viridis(0.15), plt.cm.viridis(0.55)          # species 1, species 2 (as TE1)
V15, V65 = plt.cm.viridis(0.15), plt.cm.viridis(0.65)        # TC3: static, driven
BAND = 0.25                                                  # alpha of the +/-1 sigma bands
SUMMARY = []


def caption(file, text):
    print(f"caption {file}: {text}")
    SUMMARY.append(f"caption {file}: {text}")


def save(fig, path):
    os.makedirs(os.path.dirname(path), exist_ok=True)
    fig.savefig(path, dpi=PRES_DPI, bbox_inches="tight")
    plt.close(fig)
    print(f"wrote {path}")


def write_csv(path, header, names, rows):
    with open(path, "w", newline="\n") as f:
        for h in [f"script: {SCRIPT}"] + header:
            f.write(f"# {h}\n")
        f.write(",".join(names) + "\n")
        for r in rows:
            f.write(",".join(x if isinstance(x, str) else repr(x) for x in r) + "\n")
    print(f"wrote {path}")


# ---- runs (the same Run objects, names and seeds as test_kmc_2species.py) ----------------

def static_runs():
    runs = {r.name: r for r in tk.sym_runs()}
    big = tk.Run("TK3_N200_static", 200, 1, 1, B0, B0, 1, 1e4, 2e7, 1201,
                 "--blocks", 200, "--series", 20000)
    out = tk.execute([runs["B4_N6_long"], runs["B3_N8"], big], True)
    return out["B4_N6_long"], out["B3_N8"], out["TK3_N200_static"]


def drive_run_tau30():
    run = [r for r in tk.phase_runs() if r.name == "B10_tau30"]
    return tk.execute(run, True)["B10_tau30"]


def events(o):
    return tk.stat(o, "events")


def p_matrix(o, N, section="p_joint"):
    p, e = np.zeros((N + 1, N + 1)), np.zeros((N + 1, N + 1))
    for (a, b), (P, E) in tk.pjoint(o, section).items():
        p[a, b], e[a, b] = P, E
    return p, e


# ---- helpers of the p(n1, n2) panels (as TE2 of stage 5) ---------------------------------

def hdr_cells(p, mass):
    """Highest-probability set of lattice points holding at least the given mass.

    Points (n1, n2) are added in order of decreasing p until the cumulative probability
    reaches mass; returns (boolean mask over p, mass actually enclosed).
    """
    order = np.argsort(p, axis=None)[::-1]
    cum = np.cumsum(p.flat[order])
    k = int(np.searchsorted(cum, mass * cum[-1])) + 1
    mask = np.zeros(p.size, bool)
    mask[order[:k]] = True
    return mask.reshape(p.shape), cum[k - 1] / cum[-1]


def cell_outline(ax, mask, up, **kw):
    """Outline of the union of unit cells centred on the True points of mask[n1, n2]."""
    img = np.kron(mask.T.astype(float), np.ones((up, up)))  # rows: n2, columns: n1
    n = mask.shape[0]
    x = (np.arange(n * up) + 0.5) / up - 0.5
    img = np.pad(img, 1)
    x = np.concatenate([[x[0] - 1 / up], x, [x[-1] + 1 / up]])
    ax.contour(x, x, img, levels=[0.5], **kw)


def p_panel(fig, ax, p, N, legend=True, smooth=0.0, scale=1.0, clabel=r"$p(n_1, n_2)$"):
    """Heat map of p(n1, n2) (forbidden n1 + n2 > N blank) with the HDR outlines.

    smooth > 0: the cells of each region are selected from p smoothed with a Gaussian of
    that width (cells), which removes single-cell noise from the outline; the mass returned
    is always that of the unsmoothed p inside the region. The heat map is never smoothed.
    """
    n = np.arange(N + 1)
    n1, n2 = np.meshgrid(n, n, indexing="ij")
    edges = np.arange(N + 2) - 0.5
    allowed = n1 + n2 <= N
    mesh = ax.pcolormesh(edges, edges, np.ma.masked_where(~allowed, scale * p).T,
                         cmap="viridis", vmin=0, rasterized=True)
    cb = fig.colorbar(mesh, ax=ax, pad=0.03, fraction=0.046)
    cb.set_label(clabel)
    cb.ax.minorticks_off()
    sel = p
    if smooth > 0:
        sel = np.where(allowed, gaussian_filter(p, smooth, mode="constant"), 0.0)
    masses = []
    for q, lw, ls in HDR:
        mask, _ = hdr_cells(sel, q)
        masses.append(p[mask].sum() / p.sum())
        halo = [matplotlib.patheffects.withStroke(linewidth=lw + 2.0, foreground="white")]
        cell_outline(ax, mask, 40 if N <= 12 else 2, colors=["k"], linewidths=lw,
                     linestyles=ls, path_effects=halo)
        ax.plot([], [], ls, color="k", lw=lw, path_effects=halo, label=f"{int(q * 100)} %")
    if legend:
        ax.legend(loc="lower center", bbox_to_anchor=(0.5, 1.0), ncol=2)
    ax.set(xlim=(-0.5, N + 0.5), ylim=(-0.5, N + 0.5), xlabel="$n_1$", ylabel="$n_2$",
           aspect="equal")
    if N <= 12:
        ax.set(xticks=n, yticks=n)
        ax.minorticks_off()
    return masses


# ---- TK1: profiles -----------------------------------------------------------------------

def profiles_panel(ax, o6, o8):
    """TK1 content (also TC4 panel a): BKL rho1, rho2 at N = 6, 8 on the exact lines of TE1,
    with the legend handles. Returns the z values and the band half-widths."""
    te3 = tk.load_te3()
    ex8 = EX.solve(8, EX.article_rates(B0, B0))
    exact = {6: (te3["rho1"], te3["rho2"]), 8: (ex8["rho1"], ex8["rho2"])}
    zs, halfw = [], []
    for N, o, filled in ((6, o6, False), (8, o8, True)):
        prof = tk.table(o, "profile")                     # i, rho1, err1, rho2, err2
        i = prof[:, 0]
        for k, (col, mk) in enumerate(((C1, "o"), (C2, "s"))):
            rho, err, ref = prof[:, 1 + 2 * k], prof[:, 2 + 2 * k], exact[N][k]
            ax.plot(i, ref, "-", color=col, lw=2.0, zorder=1)   # exact: wide, under
            ax.fill_between(i, rho - err, rho + err, color=col, alpha=BAND, lw=0, zorder=2)
            # BKL marker unchanged, on a white underlay 0.8 pt wider on every side
            ax.plot(i, rho, mk, color="white", ms=7.1, mew=0, zorder=3)
            ax.plot(i, rho, mk, color=col, ms=4.5, mfc=col if filled else "white",
                    zorder=4)
            zs += list((rho - ref) / err)
            halfw += list(err)
    ax.plot([], [], "o", color=C1, ms=4.5, label=r"$\rho_1$")
    ax.plot([], [], "s", color=C2, ms=4.5, label=r"$\rho_2$")
    ax.plot([], [], "o", color="0.3", mfc="white", ms=4.5, label="$N=6$")
    ax.plot([], [], "o", color="0.3", ms=4.5, label="$N=8$")
    ax.plot([], [], "-", color="0.3", lw=2.0, label="exact")
    ax.set(xlim=(0.5, 8.5), ylim=(0.28, 0.57), xlabel="site $i$", ylabel="density",
           xticks=np.arange(1, 9))
    ax.xaxis.set_minor_locator(matplotlib.ticker.NullLocator())
    return np.array(zs), halfw


def figure_TK1(o6, o8):
    name = "TK1_kmc_profiles_N6_N8.png"
    with plt.rc_context(PRES_RC):
        fig, ax = plt.subplots(figsize=(5.0, 3.8))
        zs, halfw = profiles_panel(ax, o6, o8)
        ax.legend(loc="lower center", bbox_to_anchor=(0.5, 1.0), ncol=5, columnspacing=1.0,
                  handletextpad=0.4)
        save(fig, os.path.join(FIG_DIR, name))
    caption(name, "BKL stationary density profiles rho1(i) (circles) and rho2(i) (squares) vs "
            "site i, open symbols N = 6, filled N = 8; alpha1 = alpha2 = delta = 1, beta1 = "
            f"beta2 = {B0}; light bands: BKL +/-1 sigma (half-width {min(halfw):.1e} to "
            f"{max(halfw):.1e}, narrower than the symbols); lines: the exact site values of "
            "TE1 (stage 5), joined. Runs: N = 6 data/B4_N6_long.csv "
            f"({events(o6):.3g} events, T = 6.25e7), N = 8 data/B3_N8.csv "
            f"({events(o8):.3g} events, T = 5e7), sigma from 200 blocks. "
            f"{zs.size} site values: max |z| = "
            f"{np.max(np.abs(zs)):.2f} (B3 in data/test_report_kmc2.md is the gate). "
            "CP symmetry: rho2(i) = rho1(N+1-i)")


# ---- TK2, TK3: joint distribution --------------------------------------------------------

def p_caption_hdr(masses):
    return ("black outlines (white halo): discrete highest-probability regions, the smallest "
            "sets of points taken in order of decreasing p that reach 75 % (dashed) and 25 % "
            "(solid) of the probability; they enclose "
            + " and ".join(f"{100 * m:.1f} %" for m in masses))


def figure_TK2(o6):
    name = "TK2_kmc_p_n1n2_N6.png"
    p, e = p_matrix(o6, 6)
    te3 = tk.load_te3()
    z = [(p[a, b] - te3["pj"][(a, b)]) / e[a, b] for (a, b) in te3["pj"]]
    with plt.rc_context(PRES_RC):
        fig, ax = plt.subplots(figsize=(4.6, 4.0))
        masses = p_panel(fig, ax, p, 6)
        save(fig, os.path.join(FIG_DIR, name))
    i_max = np.unravel_index(np.argmax(p), p.shape)
    caption(name, f"BKL joint distribution p(n1, n2), N = 6, alpha = delta = 1, beta1 = beta2 "
            f"= {B0}, run data/B4_N6_long.csv ({events(o6):.3g} events, T = 6.25e7): each "
            "cell is one of the 28 allowed points, coloured by p (viridis); n1 + n2 > N is "
            "forbidden and blank; " + p_caption_hdr(masses) + ", the same cells as the exact "
            f"TE2. Maximum at (n1, n2) = ({i_max[0]}, {i_max[1]}), p = {p.max():.4f}; against "
            f"the exact TE2 values max |z| = {np.max(np.abs(z)):.2f} over the 28 cells "
            "(T^2 gate B4 in data/test_report_kmc2.md)")
    return p


def figure_TK3(o6, o200):
    name = "TK3_kmc_p_n1n2_N6_N200.png"
    N = 200
    p6, _ = p_matrix(o6, 6)
    p, e = p_matrix(o200, N)
    pf, _ = p_matrix(o200, N, "p_folded")
    write_tk3_csv(o200, p, e, pf)
    with plt.rc_context(PRES_RC):
        fig, axes = plt.subplots(1, 2, figsize=(8.6, 3.9))
        m6 = p_panel(fig, axes[0], p6, 6, legend=False)
        m200 = p_panel(fig, axes[1], p, N, legend=False, smooth=SMOOTH_N200, scale=1e4,
                       clabel=r"$10^{4}\,p(n_1, n_2)$")
        axes[1].set(xticks=np.arange(0, N + 1, 50), yticks=np.arange(0, N + 1, 50))
        fig.subplots_adjust(wspace=0.45)
        fig.canvas.draw()                                    # legend just above the axes
        top = axes[0].get_position().y1
        h, lab = axes[0].get_legend_handles_labels()
        fig.legend(h, lab, loc="lower center", bbox_to_anchor=(0.5, top + 0.005), ncol=2)
        save(fig, os.path.join(FIG_DIR, name))
    ser = tk.table(o200, "series")
    d = ser[:, 1] - ser[:, 2]
    flips = int(np.sum(np.sign(d[1:]) * np.sign(d[:-1]) < 0))
    asym = 0.5 * np.sum(np.abs(p - p.T))                     # = sum |p - p_folded|
    up = np.triu(np.ones_like(p, bool), 1) & (e ** 2 + e.T ** 2 > 0)
    z_asym = np.sqrt(np.mean((p - p.T)[up] ** 2 / (e ** 2 + e.T ** 2)[up]))
    dn, dn_err = tk.quantity(o200, "n1_minus_n2")
    caption(name, f"BKL joint distribution p(n1, n2) at beta1 = beta2 = {B0}, alpha = delta = "
            "1: left N = 6 (the panel of TK2), right N = 200, unfolded; n1 + n2 > N blank; "
            + p_caption_hdr(m6) + " (N = 6) and " + " and ".join(f"{100 * m:.1f} %" for m in m200)
            + f" (N = 200; the N = 200 regions are selected on p smoothed with a Gaussian of "
            f"{SMOOTH_N200:g} cells, which only removes single-cell noise from the outline; the "
            "enclosed masses are those of the unsmoothed p, and the heat map is unsmoothed). "
            f"N = 200 run: t_warm = 1e4, T = 2e7, {events(o200):.3g} events "
            f"({tk.stat(o200, 'cpu_seconds'):.0f} s CPU), seed 1201, 200 blocks; the run is "
            f"ergodic between the lobes: n1 - n2 changes sign {flips} times in the 20000-point "
            f"series, <n1> - <n2> = {dn:.2f} +/- {dn_err:.2f}, and the unfolded and folded "
            f"histograms differ by sum |p - p_folded| = {asym:.3f} (1 = one lobe only), with "
            f"rms z = {z_asym:.2f} for p(n1, n2) - p(n2, n1) over {int(up.sum())} cell pairs, "
            "i.e. statistical noise, so the folded histogram would look the same. Data: "
            "data/TK3_kmc_p_n1n2_N200_b0.275.csv")


def write_tk3_csv(o, p, e, pf):
    N = p.shape[0] - 1
    rows = [(a, b, f"{p[a, b]:.7g}", f"{e[a, b]:.3g}", f"{pf[a, b]:.7g}") for a in range(N + 1) for b in range(N + 1 - a)
            if p[a, b] > 0 or pf[a, b] > 0]
    write_csv(os.path.join(tk.DATA, "TK3_kmc_p_n1n2_N200_b0.275.csv"),
              ["program: tasep2 (BKL), run data/TK3_N200_static.csv",
               f"N = 200, alpha1 = alpha2 = 1, beta1 = beta2 = {B0}, delta = gamma1 = gamma2 = 1",
               f"t_warm = 1e4, T = 2e7, seed = 1201, events = {events(o):.0f}, 200 blocks",
               "P: time-weighted p(n1, n2) (7 significant digits), error: from the 200 blocks "
               "(3 digits), P_folded = [p(n1,n2) + p(n2,n1)]/2",
               f"only the {len(rows)} cells with P > 0 or P_folded > 0 of the "
               f"{(N + 1) * (N + 2) // 2} allowed cells n1 + n2 <= N are listed"],
              ["n1", "n2", "P", "error", "P_folded"], rows)


# ---- TC1: all 729 configuration probabilities --------------------------------------------

def figure_TC1(o6):
    name = "TC1_kmc_vs_exact_P_c_N6.png"
    te3 = tk.load_te3()
    cfg = tk.table(o6, "config")                              # c, P, error
    assert np.all(cfg[:, 0] == np.arange(729))
    P, err, Pex = cfg[:, 1], cfg[:, 2], te3["P"]
    write_tc1_csv(o6, cfg, te3)
    rel = (P - Pex) / Pex
    z = (P - Pex) / err
    lo, hi = 5e-5, 6e-2
    with plt.rc_context(PRES_RC):
        fig, ax = plt.subplots(figsize=(4.0, 4.0))
        ax.plot([lo, hi], [lo, hi], "-", color="k", lw=0.6, zorder=1)
        ax.loglog(Pex, P, "o", color=plt.cm.viridis(0.3), ms=2.6, mew=0, alpha=0.85,
                  zorder=2)
        ax.set(xlim=(lo, hi), ylim=(lo, hi), aspect="equal",
               xlabel=r"$P_{\mathrm{exact}}(c)$", ylabel=r"$P_{\mathrm{BKL}}(c)$")
        save(fig, os.path.join(CMP_DIR, name))
    caption(name, "headline verification: BKL probability P_BKL(c) of every one of the 3^6 = "
            "729 configurations c of the N = 6 lattice against the exact stationary P_exact(c) "
            f"(TE3, stage 5), log-log, equal aspect; alpha = delta = 1, beta1 = beta2 = {B0}; "
            f"thin line y = x. Run data/B4_N6_long.csv: {events(o6):.4g} events "
            f"(T = 6.25e7, {events(o6) / 36:.3g} MCS), sigma from 200 blocks. "
            f"P_exact spans {Pex.min():.2g} to {Pex.max():.2g} "
            f"({np.log10(Pex.max() / Pex.min()):.1f} decades); rms relative error "
            f"{np.sqrt(np.mean(rel ** 2)):.4f}, max {np.max(np.abs(rel)):.4f} (0.0160 at 1e7 "
            f"events: 1/sqrt(events) scaling); chi2/dof = {np.sum(z ** 2) / 728:.3f} "
            f"(dof = 728), max |z| = {np.max(np.abs(z)):.2f}. Data: "
            "6) Two-Species BKL Monte Carlo/data/TC1_kmc_P_N6_b0.275.csv")


def write_tc1_csv(o, cfg, te3):
    conf = [line.split(",")[1] for line in open(tk.TE3_CSV) if line[:1].isdigit()]
    rows = [(int(c), s, int(a), int(b), P, e, x)
            for (c, P, e), s, a, b, x in zip(cfg, conf, te3["n1"], te3["n2"], te3["P"])]
    write_csv(os.path.join(tk.DATA, "TC1_kmc_P_N6_b0.275.csv"),
              ["program: tasep2 (BKL), run data/B4_N6_long.csv; P_exact from "
               "'5) Two-Species TASEP Exact/data/TE3_exact_P_N6_b0.275.csv'",
               f"N = 6, alpha1 = alpha2 = 1, beta1 = beta2 = {B0}, delta = gamma1 = gamma2 = 1",
               f"t_warm = 1e3, T = 6.25e7, seed = 302, events = {events(o):.0f}, 200 blocks",
               "c = sum_i tau_i 3^(i-1); config = tau_1 ... tau_N (0 empty, 1, 2); "
               "P_BKL: time-weighted, error: from the 200 blocks"],
              ["c", "config", "n1", "n2", "P_BKL", "error", "P_exact"], rows)


# ---- TC2: driven, one period -------------------------------------------------------------

def figure_TC2(od, tau=30.0):
    name = "TC2_kmc_vs_exact_n_t_N6_tau30.png"
    e4 = tk.load_e4()[tau]
    ph = tk.table(od, "phase")
    cols = od["phase"][0]
    x = ph[:, cols.index("t")] / tau
    t_ex = np.append(np.arange(100) / 100, 1.0)
    zs, dev = [], []
    with plt.rc_context(PRES_RC):
        fig, ax = plt.subplots(figsize=(5.0, 3.6))
        for key, col, lab in (("n1", plt.cm.viridis(0.15), r"$\langle n_1\rangle$"),
                              ("n2", plt.cm.viridis(0.7), r"$\langle n_2\rangle$")):
            ref = e4[key]
            v, err = ph[:, cols.index(key)], ph[:, cols.index(key + "_err")]
            ax.plot(t_ex, np.append(ref, ref[0]), "-", color=col, lw=2.8, zorder=1)
            ax.fill_between(x, v - err, v + err, color=col, alpha=BAND, lw=0, zorder=2)
            ax.plot(x, v, "o", color=col, ms=2.4, mec="white", mew=0.8, zorder=3, label=lab)
            zs += list((v - ref) / err)
            dev += list(np.abs(v - ref))
        ax.plot([], [], "-", color="0.3", lw=2.8, label="exact")
        ax.axvline(0.5, color="0.6", lw=0.7, zorder=0)
        ax.legend(loc="lower center", bbox_to_anchor=(0.5, 1.0), ncol=3, markerscale=2.0)
        ax.set(xlim=(0, 1), xlabel=r"phase $t/\tau$", ylabel="mean particle number")
        save(fig, os.path.join(CMP_DIR, name))
    zs = np.array(zs)
    periods = int(float(od["header"].get("periods", 200000)))
    caption(name, "periodic state under the square-wave drive, N = 6, beta0 = "
            f"{B0}, dbeta = 0.1, tau = {tau:g}: dots <n1>(t_i), <n2>(t_i) from BKL "
            "(stroboscopic estimator: the instantaneous n at t_i = i tau/100, i = 0..99, "
            f"averaged over {periods} periods after 20 warm-up periods, sigma from 400 blocks "
            "of whole periods; light bands +/-1 sigma, narrower than the dots); lines: the "
            "exact Floquet result of TE4 (stage 5, data/E4_floquet_N6_db0.100.csv); first half "
            "(t/tau < 1/2, thin line at 1/2): beta1 = 0.175, beta2 = 0.375. Run "
            f"data/B10_tau30.csv ({events(od):.3g} events). max |BKL - exact| = "
            f"{max(dev):.4f}; 200 points: max |z| = "
            f"{np.max(np.abs(zs)):.2f} (B10 in data/test_report_kmc2.md is the gate)")


# ---- TC3: convergence, relative rms error vs run length ---------------------------------

TC3_CSV = os.path.join(tk.DATA, "TC3_kmc_rms_error_vs_run_length_N6.csv")
B12_SEEDS = 20
SIG_LOG = 1 / np.sqrt(2 * B12_SEEDS)     # sigma of ln(rms) for an rms over 20 seeds


def b12_rows():
    """The B12 runs of test_kmc_2species.py (same names, seeds) -> one row per run length."""
    Ts = 10.0 ** np.arange(4.0, 6.01, 0.5)
    Ps = [1000, 3160, 10000, 31620, 100000]
    runs = [tk.Run(f"B12_T{T:.0f}_s{s}", 6, 1, 1, B0, B0, 1, 1e3, T, 12000 + 100 * j + s,
                   "--series", 0) for j, T in enumerate(Ts) for s in range(B12_SEEDS)]
    runs += [tk.drive_run(f"B12_P{P}_s{s}", 6, 30.0, P, 12500 + 100 * j + s, blocks=20)
             for j, P in enumerate(Ps) for s in range(B12_SEEDS)]
    out = tk.execute(runs, True)
    J_ex = tk.D1[6][0]
    n1_ex = tk.load_e4()[30.0]["n1"]
    rows = []
    for series, xs, warm, name, err, norm in [
            ("static", Ts, 1e3, lambda x, s: f"B12_T{x:.0f}_s{s}",
             lambda o: tk.quantity(o, "J1_exit")[0] - J_ex, J_ex),
            ("driven", Ps, 20, lambda x, s: f"B12_P{int(x)}_s{s}",
             lambda o: np.sqrt(np.mean((tk.table(o, "phase")[:, 2] - n1_ex) ** 2)),
             float(np.mean(n1_ex)))]:
        for x in xs:
            os_ = [out[name(x, s)] for s in range(B12_SEEDS)]
            rms = float(np.sqrt(np.mean([err(o) ** 2 for o in os_])))
            ev = float(np.mean([events(o) for o in os_]))         # incl. the warm-up
            ev_meas = ev * float(x) / (float(x) + warm)           # measurement window
            rows.append((series, float(x), ev, ev_meas, ev_meas / 36, rms, norm, rms / norm))
    return rows


def data_TC3():
    if not os.path.exists(TC3_CSV):
        write_csv(TC3_CSV,
                  ["B12 of test_kmc_2species.py: N = 6, alpha = delta = 1, beta0 = 0.275, 20 "
                   "independent seeds per run length",
                   "static: rms over the seeds of J1_exit - J (exact J = 0.148156268043), run "
                   "length T (time units), t_warm = 1e3",
                   "driven: tau = 30, dbeta = 0.1; per seed the rms over the 100 phases of "
                   "<n1>(t_i) - exact (stroboscopic, E4), then rms over the seeds; run length "
                   "in periods, 20 warm-up periods; normaliser = phase average of the exact <n1>",
                   "events_total: mean over the seeds, incl. warm-up; events = events_total "
                   "* length / (length + warm) (measurement window); MCS = events / N^2",
                   "rms_rel = rms_abs / normaliser; sigma of ln(rms) = 1/sqrt(2 * 20) = "
                   f"{SIG_LOG:.4f}"],
                  ["series", "length", "events_total", "events", "MCS", "rms_abs", "normaliser",
                   "rms_rel"], b12_rows())
    rows = [ln.strip().split(",") for ln in open(TC3_CSV) if not ln.startswith("#")][1:]
    d = {}
    for r in rows:
        d.setdefault(r[0], []).append([float(x) for x in r[1:]])
    return {k: np.array(v) for k, v in d.items()}   # columns: length .. rms_rel


def b12_fit(length, rms):
    """Weighted fit of ln rms on ln length, as B12: returns slope and its error."""
    X = np.vstack([np.ones(length.size), np.log(length)]).T
    w = np.full(length.size, 1 / SIG_LOG ** 2)
    cov = np.linalg.inv(X.T @ (w[:, None] * X))
    return (cov @ X.T @ (w * np.log(rms)))[1], np.sqrt(cov[1, 1])


def figure_TC3():
    name = "TC3_kmc_rel_rms_error_vs_run_length_N6.png"
    d = data_TC3()
    style = {"static": ("o", V15, V15, r"static, $J_1$"),
             "driven": ("s", V65, "white", r"driven, $\langle n_1\rangle(t_i)$, $\tau = 30$")}
    with plt.rc_context(PRES_RC):
        fig, ax = plt.subplots(figsize=(5.0, 3.8))
        allx = np.concatenate([d[k][:, 2] for k in d])
        ally = np.concatenate([d[k][:, 6] for k in d])
        x0, y0 = np.exp(np.mean(np.log(allx))), np.exp(np.mean(np.log(ally)))
        xr = np.array([8e3, 1e7])
        ax.plot(xr, y0 * (xr / x0) ** -0.5, "-", color="0.5", lw=0.7, zorder=1)
        for k in ("static", "driven"):
            mk, c, face, lab = style[k]
            x, y = d[k][:, 2], d[k][:, 6]
            ax.fill_between(x, y * np.exp(-SIG_LOG), y * np.exp(SIG_LOG), color=c, alpha=BAND,
                            lw=0, zorder=2)
            ax.plot(x, y, mk, ms=7.5, mfc=face, mec=c if k == "driven" else "white",
                    mew=1.4 if k == "driven" else 0.8, zorder=4, label=lab)
            if k == "driven":                                 # thin white edge outside
                ax.plot(x, y, mk, ms=9.3, mfc="white", mec="white", mew=0, zorder=3)
        ax.set_xscale("log")
        ax.set_yscale("log")
        ax.legend(loc="lower center", bbox_to_anchor=(0.5, 1.0), ncol=2)
        ax.set(xlim=xr, ylim=(1e-3, 5e-2), xlabel="run length (events)",
               ylabel="relative rms error")
        ax.yaxis.set_minor_formatter(matplotlib.ticker.NullFormatter())
        save(fig, os.path.join(CMP_DIR, name))
    parts = []
    for k, what in (("static", "J1, normalised by the exact J = 0.148156268043, T = 1e4 ... "
                     "1e6"),
                    ("driven", "<n1>(t_i), rms over the 100 phases, normalised by the phase "
                     f"average of the exact <n1> = {d['driven'][0, 5]:.4f}, 1000 ... 100000 "
                     "periods")):
        a = d[k]
        sl, er = b12_fit(a[:, 0], a[:, 4])
        parts.append(f"{k} series ({what}): fitted slope {sl:.3f} +/- {er:.3f}; mean relative error "
                     f"{np.mean(a[:, 6]):.4f} over the five lengths, {a[-1, 6]:.5f} at the "
                     "longest; absolute rms " + ", ".join(f"{v:.2g}" for v in a[:, 4])
                     + "; run lengths " + ", ".join(f"{e:.3g}" for e in a[:, 2]) + " events = "
                     + ", ".join(f"{m:.0f}" for m in a[:, 3]) + " MCS")
    caption(name, "convergence of the two-species BKL code, N = 6, alpha = delta = 1, beta0 = "
            f"{B0}: relative rms deviation from the exact value over {B12_SEEDS} independent "
            "seeds (test B12) vs run length in events of the measurement window (warm-up "
            "excluded; 1 MCS = N^2 = 36 events), log-log. Filled circles: constant rates; open "
            "squares: square-wave drive, tau = 30, dbeta = 0.1, stroboscopic estimator. Light "
            f"bands: +/-1 sigma of an rms over {B12_SEEDS} seeds, a factor exp(+/-{SIG_LOG:.3f}). "
            "Thin line: slope -1/2 through the geometric centre of the ten points. "
            + "; ".join(parts) + ". Slopes fitted on ln(rms) vs ln(T or periods) with "
            "sigma(ln rms) = 1/sqrt(40), as B12 (both within 3 sigma of -1/2; the driven "
            "0.019 -> 0.017 step is ordinary sampling scatter and is kept). Data: "
            "6) Two-Species BKL Monte Carlo/data/TC3_kmc_rms_error_vs_run_length_N6.csv")


# ---- TC4, TC5, TC6: standalone full-width slide figures --------------------------------

BEAMER_RC = dict(PRES_RC, **{"axes.labelsize": 11, "xtick.labelsize": 10, "ytick.labelsize": 10,
                             "legend.fontsize": 9})        # full-width slide: one step larger
BEAMER_SIZE = (6.4, 3.6)                                     # one panel, full frame width
RETIRED = ("TC4_kmc_vs_exact_profiles_J_plane_N6.png",)      # replaced; caption line dropped
RATE_UNIT = r"(units of $\gamma$)"                           # gamma1 = gamma2 = 1: hop rate


def bkl_marker(ax, x, y, mk, col, ms=5.5, filled=True, zorder=4, **kw):
    """BKL marker with a thin white rim, drawn over the exact line."""
    ax.plot(x, y, mk, color=col, ms=ms, mfc=col if filled else "white", mec="white"
            if filled else col, mew=0.8, zorder=zorder, **kw)


def legend_rows(ax, order=None, ncol=3):
    """Legend above the axes, read row by row (matplotlib fills it column by column)."""
    h, lab = ax.get_legend_handles_labels()
    if order is not None:
        h, lab = [h[i] for i in order], [lab[i] for i in order]
    rows = -(-len(h) // ncol)
    idx = [r * ncol + c for c in range(ncol) for r in range(rows) if r * ncol + c < len(h)]
    ax.legend([h[i] for i in idx], [lab[i] for i in idx], loc="lower center",
              bbox_to_anchor=(0.5, 1.0), ncol=ncol, columnspacing=1.0, handletextpad=0.4)


def exact_solve(N, r):
    """Steady state by the B.3 power iteration; sparse LU where B.3 refuses (too stiff)."""
    L = EX.build_generator(N, r)
    try:
        P, method = EX.steady_state(L)[0], "power"
    except RuntimeError:
        P, method = EX.steady_state_lu(L), "lu"
    return P, method


def binder_of_p(p_d):
    """U = 1 - <d^4>/(3<d^2>^2) from {d: P(d)}."""
    d = np.array(list(p_d), dtype=float)
    p = np.array(list(p_d.values()))
    p = p / p.sum()
    return 1.0 - (p * d ** 4).sum() / (3.0 * (p * d ** 2).sum() ** 2)


def read_table(path):
    rows = [ln.strip().split(",") for ln in open(path) if not ln.startswith("#")]
    return {k: np.array([float(r[i]) for r in rows[1:]]) for i, k in enumerate(rows[0])}


def figure_TC4(o6, o8):
    name = "TC4_kmc_vs_exact_profiles_N6_N8.png"
    with plt.rc_context(BEAMER_RC):
        fig, ax = plt.subplots(figsize=BEAMER_SIZE)
        zs, halfw = profiles_panel(ax, o6, o8)
        ax.set(xlabel="site $i$ (lattice index)",
               ylabel=r"density $\rho_k(i)$ (particles per site)")
        ax.legend(loc="lower center", bbox_to_anchor=(0.5, 1.0), ncol=5, columnspacing=1.0,
                  handletextpad=0.4)
        save(fig, os.path.join(CMP_DIR, name))
    caption(name, "BKL against exact: stationary density profiles rho1(i) (circles) and rho2(i) "
            "(squares) vs site i, open symbols N = 6, filled N = 8; alpha1 = alpha2 = 1, beta1 "
            f"= beta2 = {B0}, delta = 1, gamma1 = gamma2 = 1. Lines: exact site values (TE1, "
            "stage 5 master equation), drawn wide under the markers and joined; markers: BKL "
            "(white rim). Light bands: BKL +/-1 sigma, half-width "
            f"{min(halfw):.1e} to {max(halfw):.1e}, narrower than the markers (so mostly hidden "
            "by them). Runs: N = 6 data/B4_N6_long.csv "
            f"({events(o6):.3g} events, t_warm = 1e3, T = 6.25e7), N = 8 data/B3_N8.csv "
            f"({events(o8):.3g} events, T = 5e7), sigma from 200 blocks. {zs.size} site "
            f"values: max |z| = {np.max(np.abs(zs)):.2f}, chi2 = {np.sum(zs ** 2):.1f} for "
            f"{zs.size}. CP symmetry: rho2(i) = rho1(N+1-i). Same data as TK1, slide size")


# TC5: current J1 against beta, two species against the alpha2 = 0 one-species limit
TC5_N = (6, 8, 10)
TC5_BKL_BETAS = (0.05, 0.1, 0.15, 0.2, 0.275, 0.35, 0.45, 0.6, 0.8, 1.0)
TC5_BETAS = sorted(set(np.round(np.arange(0.05, 1.0001, 0.01), 3)) | set(TC5_BKL_BETAS))
TC5_T = 1e7
TC5_EXACT_CSV = os.path.join(tk.DATA, "TC5_exact_J1_vs_beta.csv")
TC5_BKL_CSV = os.path.join(tk.DATA, "TC5_kmc_J1_vs_beta.csv")
TC_MARK = {6: "o", 7: "D", 8: "s", 9: "v", 10: "^"}


def tc5_exact_one(args):
    N, b = args
    P, method = exact_solve(N, EX.article_rates(b, b))
    J1 = EX.observables(P, N, EX.article_rates(b, b))["J1"]
    return N, b, J1, EX.t1.current(N, 1.0, b), method


def data_TC5():
    if not os.path.exists(TC5_EXACT_CSV):
        from concurrent.futures import ProcessPoolExecutor
        jobs = [(N, b) for N in TC5_N for b in TC5_BETAS]
        with ProcessPoolExecutor(max_workers=os.cpu_count() or 2) as pool:
            rows = list(pool.map(tc5_exact_one, jobs))
        P1, _ = exact_solve(6, EX.Rates(1.0, 0.0, B0, B0, 1.0, 1.0, 1.0))
        J_a2 = EX.observables(P1, 6, EX.Rates(1.0, 0.0, B0, B0, 1.0, 1.0, 1.0))["J1"]
        n_lu = sum(r[4] == "lu" for r in rows)
        write_csv(TC5_EXACT_CSV,
                  ["program: tasep2_exact.py (stage 5) and tasep1_exact.py (stage 1)",
                   "J1_two_species: master equation, alpha1 = alpha2 = 1, beta1 = beta2 = beta, "
                   "delta = 1, gamma1 = gamma2 = 1; B.3 power iteration, sparse LU where B.3 "
                   f"refuses ({n_lu} of {len(rows)} points)",
                   "J1_one_species: alpha2 = 0 limit = one-species TASEP alpha = 1, beta, "
                   "matrix-product closed form tasep1_exact.current; check: the two-species "
                   f"master equation with alpha2 = 0 at N = 6, beta = {B0} gives {float(J_a2)!r}"],
                  ["N", "beta", "J1_two_species", "J1_one_species"],
                  [(int(N), float(b), float(J), float(J1)) for N, b, J, J1, _ in rows])
    ex_ = read_table(TC5_EXACT_CSV)
    if not os.path.exists(TC5_BKL_CSV):
        runs = [tk.Run(f"TC5_N{N}_b{b:g}", N, 1, 1, b, b, 1, 1e3, TC5_T, 5000 + 100 * N + k,
                       "--blocks", 200, "--series", 0)
                for N in TC5_N for k, b in enumerate(TC5_BKL_BETAS)]
        out = tk.execute(runs, True)
        rows = []
        for r in runs:
            N, b = int(r.args[0]), float(r.args[3])
            m = (ex_["N"] == N) & np.isclose(ex_["beta"], b)
            assert m.sum() == 1, (N, b)                      # exact value at the BKL beta
            J_ex = float(ex_["J1_two_species"][np.argmax(m)])
            J, e = tk.quantity(out[r.name], "J1_exit")
            rows.append((N, b, J, e, J_ex, (J - J_ex) / e, events(out[r.name])))
        write_csv(TC5_BKL_CSV,
                  ["program: tasep2 (BKL), runs data/TC5_N<N>_b<beta>.csv",
                   "alpha1 = alpha2 = 1, beta1 = beta2 = beta, delta = 1, gamma1 = gamma2 = 1; "
                   f"t_warm = 1e3, T = {TC5_T:g}, seeds 5000 + 100 N + k, 200 blocks",
                   "J1_bkl = J1_exit, err from the 200 blocks; J1_exact from "
                   "data/TC5_exact_J1_vs_beta.csv; z = (J1_bkl - J1_exact)/err"],
                  ["N", "beta", "J1_bkl", "err", "J1_exact", "z", "events"], rows)
    return ex_, read_table(TC5_BKL_CSV)


def figure_TC5():
    name = "TC5_kmc_vs_exact_J1_vs_beta_N6-10.png"
    ex_, b = data_TC5()
    cols = dict(zip(TC5_N, (plt.cm.viridis(0.1), plt.cm.viridis(0.45), plt.cm.viridis(0.75))))
    with plt.rc_context(BEAMER_RC):
        fig, ax = plt.subplots(figsize=BEAMER_SIZE)
        for N in TC5_N:
            m, mb = ex_["N"] == N, b["N"] == N
            c = cols[N]
            ax.plot(ex_["beta"][m], ex_["J1_one_species"][m], "--", color=c, lw=1.4, zorder=1)
            ax.plot(ex_["beta"][m], ex_["J1_two_species"][m], "-", color=c, lw=2.0, zorder=1)
            x, y, e = b["beta"][mb], b["J1_bkl"][mb], b["err"][mb]
            ax.fill_between(x, y - e, y + e, color=c, alpha=BAND, lw=0, zorder=2)
            bkl_marker(ax, x, y, TC_MARK[N], c)
        for N in TC5_N:
            ax.plot([], [], "-", marker=TC_MARK[N], color=cols[N], lw=2.0, ms=5.5, mec="white",
                    mew=0.8, label=f"$N={N}$")
        ax.plot([], [], "-", color="0.3", lw=2.0, label="two species, exact")
        ax.plot([], [], "--", color="0.3", lw=1.4, label=r"one species ($\alpha_2=0$), exact")
        ax.plot([], [], "o", color="0.3", ms=5.5, mec="white", mew=0.8, label="BKL")
        legend_rows(ax)
        lo = min(ex_["J1_two_species"].min(), ex_["J1_one_species"].min())
        hi = max(ex_["J1_two_species"].max(), ex_["J1_one_species"].max())
        pad = 0.03 * (hi - lo)
        ax.set(xlim=(0.03, 1.02), ylim=(lo - pad, hi + pad),
               xlabel=r"exit rate $\beta=\beta_1=\beta_2$ " + RATE_UNIT,
               ylabel=r"current $J_1$ " + RATE_UNIT)
        save(fig, os.path.join(CMP_DIR, name))
    at = {N: (float(ex_["J1_two_species"][(ex_["N"] == N) & np.isclose(ex_["beta"], B0)][0]),
              float(ex_["J1_one_species"][(ex_["N"] == N) & np.isclose(ex_["beta"], B0)][0]))
          for N in TC5_N}
    spread2 = max(abs(at[N][0] - at[6][0]) for N in TC5_N) / at[6][0]
    big = {N: np.max(np.abs(ex_["J1_two_species"][ex_["N"] == N]
                            - ex_["J1_two_species"][ex_["N"] == 6])) for N in TC5_N}
    rel = b["err"] / b["J1_bkl"]
    caption(name, "BKL against exact: current J1 of species 1 vs exit rate beta, N = 6, 8, 10 "
            "(dark to light; circles, squares, triangles); solid lines: exact two-species "
            "master equation (stage 5) at alpha1 = alpha2 = 1, beta1 = beta2 = beta, delta = 1, "
            "gamma1 = gamma2 = 1 (beta = 0.05..1 in steps of 0.01, plus 0.275); dashed lines: exact "
            "one-species limit alpha2 = 0 at the same sizes (only species 1 enters: "
            "one-species TASEP with alpha = 1, beta, gamma = 1, matrix-product closed form of "
            "stage 1; equal to the two-species master equation with alpha2 = 0 to round-off). "
            "The gap between solid and dashed is the cost of the opposing species: at N = 6, "
            f"beta = {B0}, J1 = {at[6][0]:.4f} against {at[6][1]:.4f}, a "
            f"{100 * (1 - at[6][0] / at[6][1]):.0f} % suppression (N = 8: "
            f"{100 * (1 - at[8][0] / at[8][1]):.0f} %, N = 10: "
            f"{100 * (1 - at[10][0] / at[10][1]):.0f} %). The N dependence is weak and the "
            "three sizes nearly coincide: at beta = "
            f"{B0} the two-species J1 of N = 8 and 10 differs from N = 6 by at most "
            f"{100 * spread2:.1f} %, over the whole range by at most {max(big.values()):.4f}. "
            f"Markers: BKL at beta = {', '.join(f'{x:g}' for x in TC5_BKL_BETAS)} (white rim), "
            f"t_warm = 1e3, T = {TC5_T:g} per point ({b['events'].min():.2g} to "
            f"{b['events'].max():.2g} events), sigma from 200 blocks; the +/-1 sigma bands "
            f"(relative error {100 * rel.min():.3f} to {100 * rel.max():.3f} %) are narrower "
            f"than the markers. {b['z'].size} points: max |z| = {np.max(np.abs(b['z'])):.2f}, "
            f"chi2 = {np.sum(b['z'] ** 2):.1f}. Data: 6) Two-Species BKL Monte Carlo/data/"
            "TC5_exact_J1_vs_beta.csv, TC5_kmc_J1_vs_beta.csv")


# TC6: Binder cumulant referenced to N = 10
TC6_N = (6, 7, 8, 9)
TC6_BKL_BETAS = tuple(np.round(np.arange(0.15, 0.4001, 0.025), 3))
TC6_REPS, TC6_T = 20, 5e6                                    # independent runs per beta and N
TC6_CSV = os.path.join(tk.DATA, "TC6_kmc_binder_ref_N10.csv")
F8B_CSV = os.path.join(tk.EXACT_DIR, "data", "F8_binder_scan.csv")
AHR_BETA, AHR_BETA_ERR = 0.275, 0.001


def binder_bkl(o, N):
    p, _ = p_matrix(o, N)
    pd = {}
    for n1 in range(N + 1):
        for n2 in range(N + 1 - n1):
            pd[n1 - n2] = pd.get(n1 - n2, 0.0) + p[n1, n2]
    return pd


def jackknife_U(pds):
    """U of the pooled P(d) of equal-length runs, sigma by delete-one jackknife."""
    keys = sorted(set().union(*pds))
    a = np.array([[pd.get(k, 0.0) for k in keys] for pd in pds])
    n = len(a)
    full = binder_of_p(dict(zip(keys, a.mean(axis=0))))
    loo = np.array([binder_of_p(dict(zip(keys, (a.sum(axis=0) - a[i]) / (n - 1))))
                    for i in range(n)])
    return full, np.sqrt((n - 1) / n * np.sum((loo - loo.mean()) ** 2))


def exact_U(N, b):
    P, _ = exact_solve(N, EX.article_rates(b, b))
    return binder_of_p(EX.p_difference(P, N))


def data_TC6():
    if not os.path.exists(TC6_CSV):
        runs = {(N, b): [tk.Run(f"TC6_N{N}_b{b:g}_r{k:02d}", N, 1, 1, b, b, 1, 1e3, TC6_T,
                                60000 + 1000 * N + 20 * j + k, "--blocks", 20, "--series", 0)
                         for k in range(TC6_REPS)]
                for N in (6, 10) for j, b in enumerate(TC6_BKL_BETAS)}
        out = tk.execute([r for rs in runs.values() for r in rs], True)
        rows = []
        for b in TC6_BKL_BETAS:
            u6, e6 = jackknife_U([binder_bkl(out[r.name], 6) for r in runs[(6, b)]])
            u10, e10 = jackknife_U([binder_bkl(out[r.name], 10) for r in runs[(10, b)]])
            x6, x10 = exact_U(6, b), exact_U(10, b)
            eD = float(np.hypot(e6, e10))
            rows.append(tuple(float(v) for v in (b, u6, e6, u10, e10, u6 - u10, eD, x6, x10,
                                                  x6 - x10, (u6 - u10 - (x6 - x10)) / eD)))
        write_csv(TC6_CSV,
                  ["program: tasep2 (BKL), runs data/TC6_N<N>_b<beta>_r<k>.csv",
                   "alpha1 = alpha2 = 1, beta1 = beta2 = beta, delta = 1, gamma1 = gamma2 = 1",
                   f"per beta and N: {TC6_REPS} independent runs, t_warm = 1e3, T = {TC6_T:g} "
                   "each, seeds 60000 + 1000 N + 20 j + k",
                   "U = 1 - <d^4>/(3<d^2>^2) of d = n1 - n2 from the pooled time-weighted "
                   "p(n1, n2); err: delete-one jackknife over the runs; D = U6 - U10, "
                   "errD = sqrt(err6^2 + err10^2) (independent runs)",
                   "exact: stage 5 master equation (B.3 power iteration); "
                   "z = (D_bkl - D_exact)/errD"],
                  ["beta", "U6_bkl", "err6", "U10_bkl", "err10", "D_bkl", "errD", "U6_exact",
                   "U10_exact", "D_exact", "z"], rows)
    return read_table(F8B_CSV), read_table(TC6_CSV)


def figure_TC6():
    name = "TC6_kmc_vs_exact_binder_ref_N10.png"
    sc, b = data_TC6()
    cols = dict(zip(TC6_N, shades_v(len(TC6_N))))
    ref = sc["N"] == 10
    with plt.rc_context(BEAMER_RC):
        fig, ax = plt.subplots(figsize=BEAMER_SIZE)
        ax.axvspan(AHR_BETA - AHR_BETA_ERR, AHR_BETA + AHR_BETA_ERR, color="0.75", lw=0,
                   zorder=0, label=r"$\beta_c=0.275(1)$, AHR")
        ax.axhline(0.0, color="0.6", lw=0.7, zorder=0)
        allD = []
        for N in TC6_N:
            m = sc["N"] == N
            D = sc["U"][m] - sc["U"][ref]
            allD += list(D)
            ax.plot(sc["beta"][m], D, "-", color=cols[N], lw=2.0, zorder=1,
                    label=f"$N={N}$, exact")
        c = cols[6]
        ax.fill_between(b["beta"], b["D_bkl"] - b["errD"], b["D_bkl"] + b["errD"], color=c,
                        alpha=BAND, lw=0, zorder=2)
        bkl_marker(ax, b["beta"], b["D_bkl"], "o", c, label="$N=6$, BKL")
        lo, hi = min(min(allD), (b["D_bkl"] - b["errD"]).min()), max(max(allD),
                                                                       (b["D_bkl"] + b["errD"]).max())
        pad = 0.04 * (hi - lo)
        ax.set(xlim=(0.145, 0.405), ylim=(lo - pad, hi + pad),
               xlabel=r"exit rate $\beta=\beta_1=\beta_2$ " + RATE_UNIT,
               ylabel=r"$U_N-U_{10}$ (dimensionless)")
        legend_rows(ax, order=[1, 2, 3, 4, 5, 0])                # AHR band last
        save(fig, os.path.join(CMP_DIR, name))
    zero = {}
    for N in TC6_N:
        m = sc["N"] == N
        D, x = sc["U"][m] - sc["U"][ref], sc["beta"][m]
        k = np.where(np.sign(D[:-1]) != np.sign(D[1:]))[0]
        zero[N] = [x[i] - D[i] * (x[i + 1] - x[i]) / (D[i + 1] - D[i]) for i in k]
    caption(name, "BKL against exact: Binder cumulant U = 1 - <d^4>/(3<d^2>^2) of d = n1 - n2, "
            "REFERENCED to N = 10: U_N - U_10 vs exit rate beta for N = 6, 7, 8, 9 (dark to "
            "light), alpha1 = alpha2 = 1, beta1 = beta2 = beta, delta = 1, gamma1 = gamma2 = 1. "
            "Lines: exact (stage 5 master equation, data/F8_binder_scan.csv, beta = 0.15..0.40 "
            "in steps of 0.01, joined). Unreferenced, the five curves U_6..U_10 overlap; "
            "referenced they fan out and cross zero (thin grey line) at beta = "
            + ", ".join(f"{zero[N][0]:.3f} (N = {N})" for N in TC6_N if zero[N])
            + " (linear interpolation between grid points; the brentq crossings of adjacent "
            "pairs are in TE6), below beta_c. Markers: BKL U_6 - U_10 at beta = "
            f"{TC6_BKL_BETAS[0]:g}..{TC6_BKL_BETAS[-1]:g} in steps of 0.025, N = 6 only "
            f"(largest separation from N = 10); per beta and size {TC6_REPS} independent runs "
            f"of T = {TC6_T:g} (t_warm = 1e3), U from the pooled p(n1, n2), sigma by jackknife "
            "over the runs, and the two independent sizes added in quadrature. Achieved "
            f"sigma(U_6 - U_10) = {b['errD'].min():.1e} to {b['errD'].max():.1e} (target "
            f"<= 4e-3; sigma(U_6) alone {b['err6'].min():.1e} to {b['err6'].max():.1e}); the "
            f"+/-1 sigma band is narrower than the markers. {b['z'].size} points: max |z| = "
            f"{np.max(np.abs(b['z'])):.2f}, chi2 = {np.sum(b['z'] ** 2):.1f}. Grey vertical "
            f"band: beta_c = {AHR_BETA}({AHR_BETA_ERR * 1000:.0f}) of Arndt, Heinzel & "
            "Rittenberg (J. Stat. Phys. 1998), extrapolated from L <= 11 (energy gaps); the "
            "zero crossings lie below it and move towards it with N, they do not reach it. "
            "Data: 6) Two-Species BKL Monte Carlo/data/TC6_kmc_binder_ref_N10.csv, "
            "5) Two-Species TASEP Exact/data/F8_binder_scan.csv")


def shades_v(n, lo=0.0, hi=0.8):
    return [plt.cm.viridis(x) for x in np.linspace(lo, hi, n)]


def main():
    o6, o8, o200 = static_runs()
    od = drive_run_tau30()
    figure_TK1(o6, o8)
    figure_TK2(o6)
    figure_TK3(o6, o200)
    figure_TC1(o6)
    figure_TC2(od)
    figure_TC3()
    figure_TC4(o6, o8)
    figure_TC5()
    figure_TC6()
    path = os.path.join(tk.DATA, "fig_summary_2species.txt")
    old = {}
    if os.path.exists(path):                               # keep captions of other figures
        for line in open(path):
            if line.startswith("caption ") and line.split(":", 1)[0][8:] not in RETIRED:
                old[line.split(":", 1)[0]] = line.rstrip("\n")
    for line in SUMMARY:
        old[line.split(":", 1)[0]] = line
    with open(path, "w", newline="\n") as f:
        f.write("\n".join(old.values()) + "\n")
    print(f"wrote {path}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
