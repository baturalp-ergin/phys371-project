"""Presentation figures of the two-species stages, the exact master equation (stage 5), the
BKL Monte Carlo with its comparison against exact (stages 6, 7), the large-N stage 8 and the
slide figures of the driven stage 9 and the pulse stage 10: a compact version of the presentation parts of the full scripts, same style, same data,
identical PNGs.
  TE1, TE2, TE4, TE5, TE6   '5) Two-Species TASEP Exact/fig_validation_2species.py'
  TK1, TK2, TK3             '6) Two-Species BKL Monte Carlo/fig_validation_kmc_2species.py'
  TC1 - TC6                 the same stage 6 script (written to '7) Comparison of BKL and
                            Exact (Two Species)/')
  TL1, TL2, TL4             '8) Two Species Large N/fig_largeN.py' (TL2: the slide version)
  TD4, TD6, TD8             '9) Two Species Large N Driven/fig_driven.py'
  TP9, TP12                 '10) Two Species Pulse Response/fig_pulse.py'
Style RC = PRES_RC of the full scripts; TC4-TC6 and TE6 use BRC (one font step larger, 6.4 x 3.6
in: standalone full-width beamer figures). Captions are written by the full scripts to
5) .../data/fig_summary_2species.txt, 6) .../data/fig_summary_2species.txt and
8) .../data/fig_summary_largeN.txt. Nothing is
computed here except TE1, TE2 and the N = 8 exact profile (under a second); everything else is
read from CSV and run files.

  python fig_2species.py                 all twenty-two figures
  python fig_2species.py tk1 tc1 ...     only these (te1 te2 te4 te5 te6 tk1 tk2 tk3 tc1 tc2
                                         tc3 tc4 tc5 tc6 tl1 tl2 tl4 td4 td6 td8 tp9 tp12)

Data read by each figure:
  TE1, TE2  solved here with tasep2_exact.py of this folder (N = 6, 8: under a second)
  TE4       5) .../data/E4_floquet_N6_db0.100.csv (made by tasep2_exact.py --floquet)
  TE5       5) .../data/F7_flip_time.csv (made by fig_validation_2species.py --only F7)
  TE6       5) .../data/TE6_binder_crossings_vs_delta.csv (delta, pair, beta_x; made by
            fig_validation_2species.py --only TE6)
  TK1       6) .../data/B4_N6_long.csv and B3_N8.csv ([profile]; tasep2 runs of
            test_kmc_2species.py), exact lines: 5) .../data/TE3_exact_P_N6_b0.275.csv (N = 6)
            and tasep2_exact.py of this folder (N = 8)
  TK2       6) .../data/B4_N6_long.csv ([p_joint])
  TK3       6) .../data/B4_N6_long.csv and TK3_N200_static.csv ([p_joint]; the N = 200 run is
            made by fig_validation_kmc_2species.py, 70 s; its p(n1, n2) is also tracked, to 7
            digits, in 6) .../data/TK3_kmc_p_n1n2_N200_b0.275.csv)
  TC1       6) .../data/B4_N6_long.csv ([config]) and 5) .../data/TE3_exact_P_N6_b0.275.csv
            (the pair is also tracked in 6) .../data/TC1_kmc_P_N6_b0.275.csv)
  TC2       6) .../data/B10_tau30.csv ([phase], stroboscopic) and 5) .../data/E4_floquet_N6_db0.100.csv
  TC3       6) .../data/TC3_kmc_rms_error_vs_run_length_N6.csv (tracked; built from the 200 B12
            runs of test_kmc_2species.py by fig_validation_kmc_2species.py)
  TC4       as TK1
  TC5       6) .../data/TC5_exact_J1_vs_beta.csv and TC5_kmc_J1_vs_beta.csv (tracked)
  TC6       5) .../data/F8_binder_scan.csv (exact U) and 6) .../data/TC6_kmc_binder_ref_N10.csv
            (tracked; BKL U_6 - U_10)
  TL1       8) .../data/TL1_p_n1n2_N200.csv (pooled p and the 75 % / 25 % regions)
  TL2       8) .../data/TL2_cond_N100_b0.2675.csv (conditioned profiles, seed-scatter errors)
  TL4       8) .../data/TL4_flip_time.csv (the three estimators, exact, [EFGM-L], L39 fit)
  TD4       9) .../data/TD4_spread_N200_db0.1.csv (Delta-bar(tau) and the two static limits)
  TD6       9) .../data/TD6_spread_scaled.csv;  TD8  9) .../data/TD8_area_N200.csv
  TP9       10) .../data/TP9_P_n1_t_N100.csv;  TP12  10) .../data/TP12_delta1_t_N100.csv
The tracked CSVs are built by the full scripts when missing (stage 8: python fig_largeN.py).
Writes, overwriting in place: 5) .../figures/TE1, TE2, TE4, TE5, TE6; 6) .../figures/TK1, TK2,
TK3; 7) Comparison of BKL and Exact (Two Species)/TC1 - TC6; 8) .../figures/TL1, TL2, TL4;
9) .../figures/TD4, TD6, TD8; 10) .../figures/TP9, TP12.
"""

import os
import sys

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.patheffects as pe  # noqa: E402
import matplotlib.pyplot as plt  # noqa: E402
import matplotlib.ticker as tk  # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import tasep2_exact as EX  # noqa: E402
from scipy.ndimage import gaussian_filter  # noqa: E402

D5 = os.path.join(HERE, "..", "5) Two-Species TASEP Exact")
FIG = os.path.join(D5, "figures")
BETA0, DPI = 0.275, 300
RC = {"font.size": 10, "axes.labelsize": 10, "xtick.labelsize": 9, "ytick.labelsize": 9,
      "legend.fontsize": 8, "legend.frameon": False,
      "xtick.direction": "in", "ytick.direction": "in", "xtick.top": True,
      "ytick.right": True, "xtick.minor.visible": True, "ytick.minor.visible": True,
      "xtick.major.size": 5, "ytick.major.size": 5, "xtick.minor.size": 2.5,
      "ytick.minor.size": 2.5}
V = plt.cm.viridis
D6 = os.path.join(HERE, "..", "6) Two-Species BKL Monte Carlo")
D7 = os.path.join(HERE, "..", "7) Comparison of BKL and Exact (Two Species)")
TE3 = os.path.join(D5, "data", "TE3_exact_P_N6_b0.275.csv")
HDR = ((0.75, 1.2, "--"), (0.25, 1.8, "-"))            # mass, line width, style


def save(fig, name):
    os.makedirs(FIG, exist_ok=True)
    fig.savefig(os.path.join(FIG, name), dpi=DPI, bbox_inches="tight")
    plt.close(fig)
    print(f"wrote {name}")


def csv(path):
    with open(path) as f:
        lines = [ln for ln in f if not ln.startswith("#")]
    names = lines[0].strip().split(",")
    rows = [ln.strip().split(",") for ln in lines[1:] if ln.strip()]
    return {n: np.array([float(r[k]) for r in rows]) for k, n in enumerate(names)}


def te1():
    col = {"rho1": V(0.15), "rho2": V(0.55), "hole": V(0.85)}
    mk = {"rho1": "o", "rho2": "s", "hole": "^"}
    lab = {"rho1": r"$\rho_1$", "rho2": r"$\rho_2$", "hole": r"$1-\rho_1-\rho_2$"}
    with plt.rc_context(RC):
        fig, ax = plt.subplots(figsize=(5.0, 3.8))
        for N, filled in ((6, False), (8, True)):
            S = EX.solve(N, EX.article_rates(BETA0, BETA0))
            for k in col:
                ax.plot(np.arange(1, N + 1), S[k], "-", marker=mk[k], color=col[k], lw=1.0,
                        ms=4.5, mfc=col[k] if filled else "white")
        for k in col:
            ax.plot([], [], "-", marker=mk[k], color=col[k], lw=1.0, ms=4.5, label=lab[k])
        ax.plot([], [], "o", color="0.3", mfc="white", ms=4.5, label="$N=6$")
        ax.plot([], [], "o", color="0.3", ms=4.5, label="$N=8$")
        ax.legend(loc="upper center", ncol=5, columnspacing=1.0, handletextpad=0.4)
        ax.set(xlim=(0.5, 8.5), ylim=(0, 0.75), xlabel="site $i$", ylabel="density")
        save(fig, "TE1_exact_profiles_N6_N8.png")


def hdr(p, mass):
    """Smallest set of highest-p points reaching the mass (discrete highest-probability region)."""
    order = np.argsort(p, axis=None)[::-1]
    cum = np.cumsum(p.flat[order])
    k = int(np.searchsorted(cum, mass * cum[-1])) + 1
    mask = np.zeros(p.size, bool)
    mask[order[:k]] = True
    return mask.reshape(p.shape)


def outline(ax, mask, **kw):
    """Outline of the unit cells centred on the True points (contour of an upsampled mask)."""
    up, n = 40, mask.shape[0]
    img = np.pad(np.kron(mask.T.astype(float), np.ones((up, up))), 1)
    x = (np.arange(n * up) + 0.5) / up - 0.5
    x = np.concatenate([[x[0] - 1 / up], x, [x[-1] + 1 / up]])
    ax.contour(x, x, img, levels=[0.5], **kw)


def te2(N=6):
    p = EX.solve(N, EX.article_rates(BETA0, BETA0))["p_joint"]
    n = np.arange(N + 1)
    n1, n2 = np.meshgrid(n, n, indexing="ij")
    e = np.arange(N + 2) - 0.5
    with plt.rc_context(RC):
        fig, ax = plt.subplots(figsize=(4.6, 4.0))
        mesh = ax.pcolormesh(e, e, np.ma.masked_where(n1 + n2 > N, p).T, cmap="viridis", vmin=0)
        cb = fig.colorbar(mesh, ax=ax, pad=0.03, fraction=0.046)
        cb.set_label(r"$p(n_1, n_2)$")
        cb.ax.minorticks_off()
        for q, lw, ls in ((0.75, 1.2, "--"), (0.25, 1.8, "-")):
            halo = [pe.withStroke(linewidth=lw + 2.0, foreground="white")]
            outline(ax, hdr(p, q), colors=["k"], linewidths=lw, linestyles=ls, path_effects=halo)
            ax.plot([], [], ls, color="k", lw=lw, path_effects=halo, label=f"{int(q * 100)} %")
        ax.legend(loc="upper right")
        ax.set(xlim=(-0.5, N + 0.5), ylim=(-0.5, N + 0.5), xticks=n, yticks=n,
               xlabel="$n_1$", ylabel="$n_2$", aspect="equal")
        ax.minorticks_off()
        save(fig, f"TE2_exact_p_n1n2_N{N}.png")


def te4(tau=30.0):
    d = csv(os.path.join(D5, "data", "E4_floquet_N6_db0.100.csv"))
    m = np.isclose(d["tau"], tau)
    t = np.append(d["t"][m], tau)
    n1, n2 = np.append(d["n1"][m], d["n1"][m][0]), np.append(d["n2"][m], d["n2"][m][0])
    with plt.rc_context(RC):
        fig, ax = plt.subplots(figsize=(5.0, 3.6))
        ax.plot(t / tau, n1, "-", color=V(0.15), lw=1.4, label=r"$\langle n_1\rangle$")
        ax.plot(t / tau, n2, "-", color=V(0.7), lw=1.4, label=r"$\langle n_2\rangle$")
        ax.axvline(0.5, color="0.6", lw=0.7, zorder=0)
        ax.legend(loc="lower center", bbox_to_anchor=(0.5, 1.0), ncol=2)
        ax.set(xlim=(0, 1), xlabel=r"phase $t/\tau$", ylabel="mean particle number")
        save(fig, f"TE4_floquet_n_t_N6_tau{tau:g}.png")


def te5():
    d = csv(os.path.join(D5, "data", "F7_flip_time.csv"))
    with plt.rc_context(RC):
        fig, ax = plt.subplots(figsize=(5.0, 3.8))
        ax.semilogy(d["N"], d["tau_flip"], "o", color=V(0.15), ms=6)
        ax.set(xlim=(3.5, 12.5), xticks=np.arange(4, 13), xlabel="system size $N$",
               ylabel=r"flip time $\tau_{\mathrm{flip}}$ (1/hop rate)")
        ax.xaxis.set_minor_locator(tk.NullLocator())
        ax.set_yticks([40, 60, 100, 200])
        ax.yaxis.set_major_formatter(tk.FormatStrFormatter("%g"))
        ax.yaxis.set_minor_formatter(tk.NullFormatter())
        save(fig, "TE5_exact_flip_time_N4-12.png")


# ---- stage 6: BKL figures (TK1-TK3 in 6) .../figures, TC1, TC2 in 7)) --------------------

def save_in(fig, folder, name):
    os.makedirs(folder, exist_ok=True)
    fig.savefig(os.path.join(folder, name), dpi=DPI, bbox_inches="tight")
    plt.close(fig)
    print(f"wrote {name}")


def run(name):
    """Sections of a tasep2 output CSV: {section: (columns, float array)}."""
    out, sec, cols, rows = {}, None, None, []
    for ln in open(os.path.join(D6, "data", name + ".csv")):
        ln = ln.rstrip("\n")
        if ln.startswith("# ["):
            if sec:
                out[sec] = (cols, np.array(rows, float))
            sec, cols, rows = ln[3:ln.index("]")], None, []
        elif ln.startswith("#") or not sec:
            continue
        elif cols is None:
            cols = ln.split(",")
        elif sec in ("profile", "p_joint", "config", "phase"):    # the numeric sections used
            rows.append([float(x) for x in ln.split(",")])
    if sec:
        out[sec] = (cols, np.array(rows, float))
    return out


def col(sec, name):
    return sec[1][:, sec[0].index(name)]


def te3():
    """Exact N = 6 configuration probabilities P(c) and the site occupations tau_i(c)."""
    rows = [ln.strip().split(",") for ln in open(TE3) if ln[:1].isdigit()]
    tau = np.array([[int(ch) for ch in r[1]] for r in rows])
    return np.array([float(r[4]) for r in rows]), tau


def pmat(o, N):
    pj = o["p_joint"][1]
    p = np.zeros((N + 1, N + 1))
    p[pj[:, 0].astype(int), pj[:, 1].astype(int)] = pj[:, 2]
    return p


def cells(ax, mask, up, **kw):
    """outline() with a chosen up-sampling (40 for N <= 12, 2 at N = 200)."""
    n = mask.shape[0]
    img = np.pad(np.kron(mask.T.astype(float), np.ones((up, up))), 1)
    x = (np.arange(n * up) + 0.5) / up - 0.5
    x = np.concatenate([[x[0] - 1 / up], x, [x[-1] + 1 / up]])
    ax.contour(x, x, img, levels=[0.5], **kw)


def panel(fig, ax, p, N, legend=True, smooth=0.0, scale=1.0, clabel=r"$p(n_1, n_2)$"):
    """Heat map of p(n1, n2) with the 75 %/25 % regions; smooth > 0 selects them on p
    smoothed by a Gaussian of that width (cells); the heat map is never smoothed."""
    n = np.arange(N + 1)
    n1, n2 = np.meshgrid(n, n, indexing="ij")
    e = np.arange(N + 2) - 0.5
    ok = n1 + n2 <= N
    mesh = ax.pcolormesh(e, e, np.ma.masked_where(~ok, scale * p).T, cmap="viridis", vmin=0,
                         rasterized=True)
    cb = fig.colorbar(mesh, ax=ax, pad=0.03, fraction=0.046)
    cb.set_label(clabel)
    cb.ax.minorticks_off()
    sel = np.where(ok, gaussian_filter(p, smooth, mode="constant"), 0.0) if smooth > 0 else p
    for q, lw, ls in HDR:
        halo = [pe.withStroke(linewidth=lw + 2.0, foreground="white")]
        cells(ax, hdr(sel, q), 40 if N <= 12 else 2, colors=["k"], linewidths=lw,
              linestyles=ls, path_effects=halo)
        ax.plot([], [], ls, color="k", lw=lw, path_effects=halo, label=f"{int(q * 100)} %")
    if legend:
        ax.legend(loc="lower center", bbox_to_anchor=(0.5, 1.0), ncol=2)
    ax.set(xlim=(-0.5, N + 0.5), ylim=(-0.5, N + 0.5), xlabel="$n_1$", ylabel="$n_2$",
           aspect="equal")
    if N <= 12:
        ax.set(xticks=n, yticks=n)
        ax.minorticks_off()


def profiles(ax):
    """TK1 content, also TC4 panel (a): BKL rho1, rho2 (N = 6 open, 8 filled) on exact lines."""
    P, tau = te3()
    S8 = EX.solve(8, EX.article_rates(BETA0, BETA0))
    exact = {6: (P @ (tau == 1), P @ (tau == 2)), 8: (S8["rho1"], S8["rho2"])}
    for N, name, filled in ((6, "B4_N6_long", False), (8, "B3_N8", True)):
        pr = run(name)["profile"][1]                         # i, rho1, err1, rho2, err2
        for k, (c, mk) in enumerate(((V(0.15), "o"), (V(0.55), "s"))):
            rho, err = pr[:, 1 + 2 * k], pr[:, 2 + 2 * k]
            ax.plot(pr[:, 0], exact[N][k], "-", color=c, lw=2.0, zorder=1)
            ax.fill_between(pr[:, 0], rho - err, rho + err, color=c, alpha=0.25, lw=0,
                            zorder=2)
            ax.plot(pr[:, 0], rho, mk, color="white", ms=7.1, mew=0, zorder=3)  # white rim
            ax.plot(pr[:, 0], rho, mk, color=c, ms=4.5, mfc=c if filled else "white",
                    zorder=4)
    ax.plot([], [], "o", color=V(0.15), ms=4.5, label=r"$\rho_1$")
    ax.plot([], [], "s", color=V(0.55), ms=4.5, label=r"$\rho_2$")
    ax.plot([], [], "o", color="0.3", mfc="white", ms=4.5, label="$N=6$")
    ax.plot([], [], "o", color="0.3", ms=4.5, label="$N=8$")
    ax.plot([], [], "-", color="0.3", lw=2.0, label="exact")
    ax.set(xlim=(0.5, 8.5), ylim=(0.28, 0.57), xlabel="site $i$", ylabel="density",
           xticks=np.arange(1, 9))
    ax.xaxis.set_minor_locator(tk.NullLocator())


def tk1():
    with plt.rc_context(RC):
        fig, ax = plt.subplots(figsize=(5.0, 3.8))
        profiles(ax)
        ax.legend(loc="lower center", bbox_to_anchor=(0.5, 1.0), ncol=5, columnspacing=1.0,
                  handletextpad=0.4)
        save_in(fig, os.path.join(D6, "figures"), "TK1_kmc_profiles_N6_N8.png")


def tk2():
    with plt.rc_context(RC):
        fig, ax = plt.subplots(figsize=(4.6, 4.0))
        panel(fig, ax, pmat(run("B4_N6_long"), 6), 6)
        save_in(fig, os.path.join(D6, "figures"), "TK2_kmc_p_n1n2_N6.png")


def tk3():
    with plt.rc_context(RC):
        fig, axes = plt.subplots(1, 2, figsize=(8.6, 3.9))
        panel(fig, axes[0], pmat(run("B4_N6_long"), 6), 6, legend=False)
        panel(fig, axes[1], pmat(run("TK3_N200_static"), 200), 200, legend=False, smooth=1.5,
              scale=1e4, clabel=r"$10^{4}\,p(n_1, n_2)$")
        axes[1].set(xticks=np.arange(0, 201, 50), yticks=np.arange(0, 201, 50))
        fig.subplots_adjust(wspace=0.45)
        fig.canvas.draw()                                   # legend just above the axes
        h, lab = axes[0].get_legend_handles_labels()
        fig.legend(h, lab, loc="lower center",
                   bbox_to_anchor=(0.5, axes[0].get_position().y1 + 0.005), ncol=2)
        save_in(fig, os.path.join(D6, "figures"), "TK3_kmc_p_n1n2_N6_N200.png")


def tc1():
    Pex, _ = te3()
    P = col(run("B4_N6_long")["config"], "P")
    lo, hi = 5e-5, 6e-2
    with plt.rc_context(RC):
        fig, ax = plt.subplots(figsize=(4.0, 4.0))
        ax.plot([lo, hi], [lo, hi], "-", color="k", lw=0.6, zorder=1)
        ax.loglog(Pex, P, "o", color=V(0.3), ms=2.6, mew=0, alpha=0.85, zorder=2)
        ax.set(xlim=(lo, hi), ylim=(lo, hi), aspect="equal",
               xlabel=r"$P_{\mathrm{exact}}(c)$", ylabel=r"$P_{\mathrm{BKL}}(c)$")
        save_in(fig, D7, "TC1_kmc_vs_exact_P_c_N6.png")


def tc2(tau=30.0):
    d = csv(os.path.join(D5, "data", "E4_floquet_N6_db0.100.csv"))
    m = d["tau"] == tau
    ph = run(f"B10_tau{tau:g}")["phase"]
    x = col(ph, "t") / tau
    with plt.rc_context(RC):
        fig, ax = plt.subplots(figsize=(5.0, 3.6))
        for key, c, lab in (("n1", V(0.15), r"$\langle n_1\rangle$"),
                            ("n2", V(0.7), r"$\langle n_2\rangle$")):
            ref, v, err = d[key][m], col(ph, key), col(ph, key + "_err")
            ax.plot(np.append(np.arange(100) / 100, 1.0), np.append(ref, ref[0]), "-", color=c,
                    lw=2.8, zorder=1)
            ax.fill_between(x, v - err, v + err, color=c, alpha=0.25, lw=0, zorder=2)
            ax.plot(x, v, "o", color=c, ms=2.4, mec="white", mew=0.8, zorder=3, label=lab)
        ax.plot([], [], "-", color="0.3", lw=2.8, label="exact")
        ax.axvline(0.5, color="0.6", lw=0.7, zorder=0)
        ax.legend(loc="lower center", bbox_to_anchor=(0.5, 1.0), ncol=3, markerscale=2.0)
        ax.set(xlim=(0, 1), xlabel=r"phase $t/\tau$", ylabel="mean particle number")
        save_in(fig, D7, f"TC2_kmc_vs_exact_n_t_N6_tau{tau:g}.png")


def tc3():
    rows = [ln.strip().split(",") for ln in open(os.path.join(
        D6, "data", "TC3_kmc_rms_error_vs_run_length_N6.csv")) if not ln.startswith("#")][1:]
    d = {}
    for r in rows:                     # length events_total events MCS rms_abs normaliser rms_rel
        d.setdefault(r[0], []).append([float(x) for x in r[1:]])
    d = {k: np.array(v) for k, v in d.items()}
    sig = 1 / np.sqrt(2 * 20)                                # sigma of ln(rms), 20 seeds
    st = {"static": ("o", V(0.15), V(0.15), r"static, $J_1$"),
          "driven": ("s", V(0.65), "white", r"driven, $\langle n_1\rangle(t_i)$, $\tau = 30$")}
    with plt.rc_context(RC):
        fig, ax = plt.subplots(figsize=(5.0, 3.8))
        x0 = np.exp(np.mean(np.log(np.concatenate([d[k][:, 2] for k in d]))))
        y0 = np.exp(np.mean(np.log(np.concatenate([d[k][:, 6] for k in d]))))
        xr = np.array([8e3, 1e7])
        ax.plot(xr, y0 * (xr / x0) ** -0.5, "-", color="0.5", lw=0.7, zorder=1)  # slope -1/2
        for k in ("static", "driven"):
            mk, c, face, lab = st[k]
            x, y = d[k][:, 2], d[k][:, 6]
            ax.fill_between(x, y * np.exp(-sig), y * np.exp(sig), color=c, alpha=0.25, lw=0,
                            zorder=2)
            ax.plot(x, y, mk, ms=7.5, mfc=face, mec=c if k == "driven" else "white",
                    mew=1.4 if k == "driven" else 0.8, zorder=4, label=lab)
            if k == "driven":
                ax.plot(x, y, mk, ms=9.3, mfc="white", mec="white", mew=0, zorder=3)
        ax.set_xscale("log")
        ax.set_yscale("log")
        ax.legend(loc="lower center", bbox_to_anchor=(0.5, 1.0), ncol=2)
        ax.set(xlim=xr, ylim=(1e-3, 5e-2), xlabel="run length (events)",
               ylabel="relative rms error")
        ax.yaxis.set_minor_formatter(tk.NullFormatter())
        save_in(fig, D7, "TC3_kmc_rel_rms_error_vs_run_length_N6.png")


BRC = dict(RC, **{"axes.labelsize": 11, "xtick.labelsize": 10, "ytick.labelsize": 10,
                  "legend.fontsize": 9})                    # standalone full-width slide figure
BSIZE = (6.4, 3.6)
RU = r"(units of $\gamma$)"


def mark(ax, x, y, mk, c, **kw):
    """BKL marker with a thin white rim."""
    ax.plot(x, y, mk, color=c, ms=5.5, mfc=c, mec="white", mew=0.8, zorder=4, **kw)


def above(ax, ncol):
    ax.legend(loc="lower center", bbox_to_anchor=(0.5, 1.0), ncol=ncol, columnspacing=1.0,
              handletextpad=0.4)


def rows3(ax, order=None):
    """Legend above the axes in 3 columns, read row by row."""
    h, lab = ax.get_legend_handles_labels()
    if order is not None:
        h, lab = [h[i] for i in order], [lab[i] for i in order]
    rows = -(-len(h) // 3)
    idx = [r * 3 + c for c in range(3) for r in range(rows) if r * 3 + c < len(h)]
    ax.legend([h[i] for i in idx], [lab[i] for i in idx], loc="lower center",
              bbox_to_anchor=(0.5, 1.0), ncol=3, columnspacing=1.0, handletextpad=0.4)


def tc4():
    """TK1 profiles at full slide width."""
    with plt.rc_context(BRC):
        fig, ax = plt.subplots(figsize=BSIZE)
        profiles(ax)
        ax.set(xlabel="site $i$ (lattice index)",
               ylabel=r"density $\rho_k(i)$ (particles per site)")
        above(ax, 5)
        save_in(fig, D7, "TC4_kmc_vs_exact_profiles_N6_N8.png")


def tc5():
    """J1 vs beta, N = 6, 8, 10: exact two species (solid), alpha2 = 0 (dashed), BKL markers."""
    e = csv(os.path.join(D6, "data", "TC5_exact_J1_vs_beta.csv"))
    b = csv(os.path.join(D6, "data", "TC5_kmc_J1_vs_beta.csv"))
    cs = {6: V(0.1), 8: V(0.45), 10: V(0.75)}
    mk = {6: "o", 8: "s", 10: "^"}
    with plt.rc_context(BRC):
        fig, ax = plt.subplots(figsize=BSIZE)
        for N in (6, 8, 10):
            m, n = e["N"] == N, b["N"] == N
            ax.plot(e["beta"][m], e["J1_one_species"][m], "--", color=cs[N], lw=1.4, zorder=1)
            ax.plot(e["beta"][m], e["J1_two_species"][m], "-", color=cs[N], lw=2.0, zorder=1)
            x, y, s = b["beta"][n], b["J1_bkl"][n], b["err"][n]
            ax.fill_between(x, y - s, y + s, color=cs[N], alpha=0.25, lw=0, zorder=2)
            mark(ax, x, y, mk[N], cs[N])
        for N in (6, 8, 10):
            ax.plot([], [], "-", marker=mk[N], color=cs[N], lw=2.0, ms=5.5, mec="white",
                    mew=0.8, label=f"$N={N}$")
        ax.plot([], [], "-", color="0.3", lw=2.0, label="two species, exact")
        ax.plot([], [], "--", color="0.3", lw=1.4, label=r"one species ($\alpha_2=0$), exact")
        ax.plot([], [], "o", color="0.3", ms=5.5, mec="white", mew=0.8, label="BKL")
        rows3(ax)
        lo = min(e["J1_two_species"].min(), e["J1_one_species"].min())
        hi = max(e["J1_two_species"].max(), e["J1_one_species"].max())
        ax.set(xlim=(0.03, 1.02), ylim=(lo - 0.03 * (hi - lo), hi + 0.03 * (hi - lo)),
               xlabel=r"exit rate $\beta=\beta_1=\beta_2$ " + RU,
               ylabel=r"current $J_1$ " + RU)
        save_in(fig, D7, "TC5_kmc_vs_exact_J1_vs_beta_N6-10.png")


def tc6():
    """U_N - U_10 vs beta, N = 6..9 exact (F8 scan); BKL U_6 - U_10; AHR beta_c band."""
    sc = csv(os.path.join(D5, "data", "F8_binder_scan.csv"))
    b = csv(os.path.join(D6, "data", "TC6_kmc_binder_ref_N10.csv"))
    cs = dict(zip((6, 7, 8, 9), (V(x) for x in np.linspace(0.0, 0.8, 4))))
    ref = sc["N"] == 10
    with plt.rc_context(BRC):
        fig, ax = plt.subplots(figsize=BSIZE)
        ax.axvspan(0.275 - 0.001, 0.275 + 0.001, color="0.75", lw=0, zorder=0, label=r"$\beta_c=0.275(1)$, AHR")
        ax.axhline(0.0, color="0.6", lw=0.7, zorder=0)
        allD = []
        for N in (6, 7, 8, 9):
            m = sc["N"] == N
            D = sc["U"][m] - sc["U"][ref]
            allD += list(D)
            ax.plot(sc["beta"][m], D, "-", color=cs[N], lw=2.0, zorder=1, label=f"$N={N}$, exact")
        lo_b, hi_b = b["D_bkl"] - b["errD"], b["D_bkl"] + b["errD"]
        ax.fill_between(b["beta"], lo_b, hi_b, color=cs[6], alpha=0.25, lw=0, zorder=2)
        mark(ax, b["beta"], b["D_bkl"], "o", cs[6], label="$N=6$, BKL")
        lo, hi = min(min(allD), lo_b.min()), max(max(allD), hi_b.max())
        ax.set(xlim=(0.145, 0.405), ylim=(lo - 0.04 * (hi - lo), hi + 0.04 * (hi - lo)),
               xlabel=r"exit rate $\beta=\beta_1=\beta_2$ " + RU,
               ylabel=r"$U_N-U_{10}$ (dimensionless)")
        rows3(ax, [1, 2, 3, 4, 5, 0])
        save_in(fig, D7, "TC6_kmc_vs_exact_binder_ref_N10.png")


def te6():
    """Exact Binder crossing loci beta_x(delta), pairs (6,7), (7,8), (8,9); AHR point."""
    rows = [ln.strip().split(",") for ln in open(os.path.join(D5, "data",
            "TE6_binder_crossings_vs_delta.csv")) if not ln.startswith("#")][1:]
    pairs = ("6-7", "7-8", "8-9")
    cs = dict(zip(pairs, (V(x) for x in np.linspace(0.1, 0.75, 3))))
    with plt.rc_context(BRC):
        fig, ax = plt.subplots(figsize=BSIZE)
        big = np.array([(float(d), float(x)) for d, q, x in rows if q == pairs[-1]])
        ax.fill_between(big[:, 0], 0.0, big[:, 1], color="0.92", lw=0, zorder=0)
        for p, mk in zip(pairs, ("o", "s", "^")):
            a = np.array([(float(d), float(x)) for d, q, x in rows if q == p])
            ax.plot(a[:, 0], a[:, 1], "-", marker=mk, color=cs[p], lw=1.6, ms=4.0,
                    label=f"$U_{{{p[0]}}}=U_{{{p[2]}}}$")
        ax.errorbar([1.0], [0.275], yerr=[0.001], fmt="s", ms=6.0, mfc="white", mec="k",
                    mew=1.0, ecolor="k", elinewidth=1.0, capsize=0, zorder=5,
                    label=r"AHR, $L\leq 11$")
        ax.set(xlim=(0.25, 3.05), ylim=(0.0, 0.40),
               xlabel=r"swap rate $\delta$ (units of $\gamma$)",
               ylabel=r"crossing $\beta_x$ (units of $\gamma$)")
        above(ax, 4)
        for y, va, txt in ((1.0, "top", "symmetric"), (0.0, "bottom", "symmetry\nbroken")):
            ax.text(1.02, y, txt, transform=ax.transAxes, ha="left", va=va, fontsize=9,
                    color="0.3")
        save(fig, "TE6_exact_binder_crossings_vs_delta.png")


# ---- stage 8: large N (TL1, TL2, TL4 in 8) .../figures), style PRES_RC of fig_largeN.py -------

D8 = os.path.join(HERE, "..", "8) Two Species Large N")
LRC = {"font.size": 9, "axes.labelsize": 10, "xtick.labelsize": 9, "ytick.labelsize": 9,
       "legend.fontsize": 8, "legend.frameon": False, "xtick.direction": "in",
       "ytick.direction": "in", "xtick.top": True, "ytick.right": True,
       "xtick.minor.visible": True, "ytick.minor.visible": True, "axes.linewidth": 0.8,
       "lines.linewidth": 1.2, "savefig.dpi": 300, "figure.dpi": 100,
       "mathtext.fontset": "dejavuserif", "font.family": "DejaVu Serif"}


def rows8(name):
    """(column names, list of string rows) of a stage-8 derived CSV."""
    lines = [ln.rstrip("\n") for ln in open(os.path.join(D8, "data", name)) if not ln.startswith("#")]
    return lines[0].split(","), [ln.split(",") for ln in lines[1:] if ln]


def save8(fig, name):
    os.makedirs(os.path.join(D8, "figures"), exist_ok=True)
    fig.savefig(os.path.join(D8, "figures", name))         # dpi 300 from LRC, no bbox_inches
    plt.close(fig)
    print(f"wrote {name}")


def tl1(N=200):
    """[YY] Fig. 1: p(n1, n2)/p_max per panel with the 75 % (dashed) / 25 % (solid) regions."""
    cols, rows = rows8("TL1_p_n1n2_N200.csv")
    ix = {c: cols.index(c) for c in ("panel", "n1", "n2", "p", "in75", "in25")}
    pan = {}
    for r in rows:
        d = pan.setdefault(r[ix["panel"]], {"p": np.zeros((N + 1, N + 1)),
                                            0.75: np.zeros((N + 1, N + 1), bool),
                                            0.25: np.zeros((N + 1, N + 1), bool)})
        a, b = int(r[ix["n1"]]), int(r[ix["n2"]])
        d["p"][a, b] = float(r[ix["p"]])
        d[0.75][a, b], d[0.25][a, b] = r[ix["in75"]] == "1", r[ix["in25"]] == "1"
    reach = np.add.outer(np.arange(N + 1), np.arange(N + 1)) <= N
    n = np.arange(N + 1)
    with plt.rc_context(LRC):
        fig, axs = plt.subplots(2, 2, figsize=(4.6, 4.1))
        fig.subplots_adjust(left=0.14, right=0.83, bottom=0.12, top=0.93, wspace=0.2, hspace=0.16)
        for k, lt in enumerate("abcd"):
            ax, d = axs.flat[k], pan[lt]
            im = ax.imshow(np.ma.masked_where(~reach, d["p"] / d["p"].max()).T, origin="lower",
                           extent=(-0.5, N + 0.5, -0.5, N + 0.5), cmap="viridis",
                           norm=matplotlib.colors.Normalize(0, 1), interpolation="nearest")
            for q, ls in ((0.75, "--"), (0.25, "-")):
                cs = ax.contour(n, n, d[q].T.astype(float), [0.5], colors="k", linestyles=ls,
                                linewidths=1.0)
                cs.set(path_effects=[pe.withStroke(linewidth=2.8, foreground="w"), pe.Normal()])
            ax.set_xlim(0, N)
            ax.set_ylim(0, N)
            ax.set_aspect("equal")
            ax.set_xticks([0, N // 2, N])
            ax.set_yticks([0, N // 2, N])
            ax.tick_params(labelbottom=k >= 2, labelleft=k % 2 == 0)
            if k >= 2:
                ax.set_xlabel(r"$n_1$ (particles)")
            if k % 2 == 0:
                ax.set_ylabel(r"$n_2$ (particles)")
            ax.text(0.0, 1.025, f"({lt})", transform=ax.transAxes, ha="left", va="bottom",
                    fontsize=10)
        cb = fig.colorbar(im, cax=fig.add_axes([0.85, 0.12, 0.025, 0.81]))
        cb.set_label(r"$p(n_1,n_2)\,/\,p_{\max}$ (dimensionless, per panel)")
        cb.ax.tick_params(direction="in")
        save8(fig, "TL1_kmc_p_n1n2_N200_YYfig1.png")


YY2_SET = (30, 40, 45, 50, 55, 60, 65, 70, 80)


def tl2():
    """[YY] Fig. 2: conditioned profiles rho_n1(i), N = 100, +-1 sigma (seed scatter) bands."""
    cols, rows = rows8("TL2_cond_N100_b0.2675.csv")
    ix = {c: cols.index(c) for c in ("n1", "i", "rho", "err_seeds")}
    cur = {}
    for r in rows:
        if int(r[ix["n1"]]) in YY2_SET:
            cur.setdefault(int(r[ix["n1"]]), []).append((int(r[ix["i"]]), float(r[ix["rho"]]),
                                                        float(r[ix["err_seeds"]])))
    cols9 = {n1: V(0.9 * k / (len(YY2_SET) - 1)) for k, n1 in enumerate(YY2_SET)}
    with plt.rc_context(LRC):
        fig = plt.figure(figsize=(4.4, 3.4))
        ax = fig.add_axes([0.15, 0.15, 0.62, 0.8])
        for k, n1 in enumerate(YY2_SET):
            a = np.array(sorted(cur[n1]))
            i, m, es = a[:, 0], a[:, 1], a[:, 2]
            ax.fill_between(i, m - es, m + es, color=cols9[n1], alpha=0.25, lw=0)
            ax.plot(i, m, color=cols9[n1], lw=1.1, ls="-" if k % 2 == 0 else "--")
        ax.set_xlim(0, 100)
        ax.set_ylim(0.2, 0.9)
        ax.set_xlabel(r"site $i$")
        ax.set_ylabel(r"$\rho_{n_1}(i)$ (dimensionless)")
        cmap = matplotlib.colors.ListedColormap([cols9[n1] for n1 in YY2_SET])
        bnd = np.arange(len(YY2_SET) + 1) - 0.5
        cb = fig.colorbar(matplotlib.cm.ScalarMappable(matplotlib.colors.BoundaryNorm(bnd, cmap.N),
                                                       cmap),
                          cax=fig.add_axes([0.8, 0.15, 0.03, 0.8]), ticks=np.arange(len(YY2_SET)))
        cb.ax.set_yticklabels([str(n1) for n1 in YY2_SET])
        cb.ax.minorticks_off()
        cb.ax.tick_params(direction="in", length=0)
        cb.set_label(r"$n_1$ (particles)")
        save8(fig, "TL2_kmc_shock_profiles_N100_YYfig2.png")


def tl4(dx=0.4, nsmall=12):
    """Flip time tau(N) at beta = 0.15: exact, the three KMC estimators, [EFGM-L], L39 fit.
    Offsets dx (ensemble left, residence right) only at N > nsmall; smaller KMC markers at N <= nsmall."""
    from matplotlib.patches import Rectangle
    cols, rows = rows8("TL4_flip_time.csv")
    g = {c: [r[cols.index(c)] for r in rows] for c in cols}

    def arr(*names):
        k = [j for j in range(len(rows)) if all(g[c][j] for c in names)]
        return np.array([[float(g[c][j]) for c in ("N",) + names] for j in k])
    ex, acf = arr("tau_exact"), arr("tau_acf", "err_acf")
    en, rs = arr("tau_ens", "err_ens"), arr("tau_res_half", "err_res_half")
    ef = arr("efgm_l_log10")
    ef = ef[ef[:, 0] <= 130]
    fit = [ln for ln in open(os.path.join(D8, "data", "TL4_flip_time.csv")) if ln.startswith("# L39")][0]
    a = float(fit.split("a = ")[1].split(" ")[0])
    b = float(fit.split("b = ")[1].split(" ")[0])
    nmin = int(fit.split("N >= ")[1].split(")")[0])
    c = {"acf": V(0.25), "ens": V(0.55), "res": V(0.78)}
    with plt.rc_context(LRC):
        fig = plt.figure(figsize=(6.6, 3.4))
        ax = fig.add_axes([0.105, 0.15, 0.535, 0.81])
        ax.set_yscale("log")
        ax.plot(ex[:, 0], ex[:, 1], "-", color="k", lw=1.1, zorder=7,
                label="exact (stage 5), $N = 4$-$12$")
        ax.fill_between(acf[:, 0], acf[:, 1] - acf[:, 2], acf[:, 1] + acf[:, 2], color=c["acf"],
                        alpha=0.25, lw=0, zorder=1)
        for arr_, sg, key in ((en, -1, "ens"), (rs, 1, "res")):
            for n_, v_, e_ in arr_:
                d_, w_ = (0.0, 0.8) if n_ <= nsmall else (sg * dx, 1.6)
                ax.add_patch(Rectangle((n_ + d_ - w_ / 2, v_ - e_), w_, 2 * e_, color=c[key],
                                       alpha=0.25, lw=0, zorder=1))
        lo, hi_ = acf[:, 0] <= nsmall, acf[:, 0] > nsmall
        ax.plot(acf[lo, 0], acf[lo, 1], "o", ms=3.6, mfc=c["acf"], mec="w", mew=0.4, zorder=4)
        ax.plot(acf[hi_, 0], acf[hi_, 1], "o", ms=5.5, mfc=c["acf"], mec="w", mew=0.6, zorder=4,
                label=r"KMC, stationary autocorrelation")
        lo, hi_ = en[:, 0] <= nsmall, en[:, 0] > nsmall
        ax.plot(en[lo, 0], en[lo, 1], "s", ms=3.4, mfc="none", mec=c["ens"], mew=0.8, zorder=5)
        ax.plot(en[hi_, 0] - dx, en[hi_, 1], "s", ms=4.6, mfc="none", mec=c["ens"], mew=1.0, zorder=5,
                label=r"KMC, ensemble decay from all-1")
        if rs.size:
            ax.plot(rs[:, 0] + dx, rs[:, 1], "^", ms=5.0, mfc="none", mec=c["res"], mew=1.0,
                    zorder=5, label=r"KMC, residence time $\tau_{\rm res}/2$")
        hi = 10 ** (ef[:, 1] + 0.05)
        ax.plot(ef[:, 0], 10 ** ef[:, 1], "D", ms=7.0, mfc="none", mec="0.35", mew=0.9, zorder=3,
                label="[EFGM-L] Fig. 4 (read)")
        nn = np.array([nmin, acf[:, 0].max()], float)
        ax.plot(nn, np.exp(a + b * nn), "--", color="k", lw=0.8, zorder=2,
                label=r"fit $\ln\tau = a + bN$, $N \geq %d$" % nmin)
        ax.set_xlim(0, 130)
        ax.set_ylim(min(ex[:, 1].min(), acf[:, 1].min()) / 2, max(acf[:, 1].max(), hi.max()) * 2)
        ax.set_xlabel(r"system size $N$ (sites)")
        ax.set_ylabel(r"flip time $\tau$ (inverse hop rate)")
        ax.legend(loc="center left", bbox_to_anchor=(1.03, 0.5), handlelength=1.6, borderaxespad=0.0)
        save8(fig, "TL4_kmc_exact_flip_time_vs_N_b0.15.png")


# ---- stages 9 and 10: periodic drive and pulse (slide figures TD4, TD6, TD8, TP9, TP12) ---------
# Same style (PRES_RC = LRC) and drawing steps as fig_driven.py / fig_pulse.py, from their products.

D9 = os.path.join(HERE, "..", "9) Two Species Large N Driven")
D10 = os.path.join(HERE, "..", "10) Two Species Pulse Response")


def table(path):
    """Header lines and {column: float array} of a derived CSV."""
    head, rows = [], []
    for ln in open(path):
        (head if ln.startswith("#") else rows).append(ln.rstrip("\n"))
    cols = rows[0].split(",")
    a = [r.split(",") for r in rows[1:] if r]
    return head, {c: np.array([x[k] for x in a]) for k, c in enumerate(cols)}


def num(d, c):
    return d[c].astype(float)


def etot(d, q):
    """Band: the larger of the block and the seed-scatter error (seed error nan -> blocks)."""
    b, s = num(d, f"{q}_err_blocks"), num(d, f"{q}_err_seeds")
    return np.maximum(b, np.where(np.isfinite(s), s, 0.0))


def band9(ax, x, y, e, color, marker, label, ms=2.6):
    ax.fill_between(x, y - e, y + e, color=color, alpha=0.25, lw=0)
    ax.plot(x, y, marker=marker, ms=ms, ls="none", lw=0.8, color=color, mfc=color, mec=color,
            label=label)


def save9(fig, folder, name):
    os.makedirs(os.path.join(folder, "figures"), exist_ok=True)
    fig.savefig(os.path.join(folder, "figures", name))
    plt.close(fig)
    print(f"wrote {name}")


def td4():
    """[YY] Fig. 4: spread against tau, (a) 0-2000 with letters A-D, (b) 2000-1e4 with E."""
    head, d = table(os.path.join(D9, "data", "TD4_spread_N200_db0.1.csv"))
    lim = [float(h.rsplit(" = ", 1)[1].split(" +- ")[0]) for h in head if h.startswith("# limit tau")]
    tau, y, e = num(d, "tau"), num(d, "spread"), etot(d, "spread")
    with plt.rc_context(LRC):
        fig, axs = plt.subplots(1, 2, figsize=(7.0, 2.9), layout="constrained")
        c = V(0.25)
        for k, (ax, lo, hi) in enumerate(((axs[0], 0, 2000), (axs[1], 2000, 10000))):
            sel = (tau >= lo) & (tau <= hi)
            band9(ax, tau[sel], y[sel], e[sel], c, "o", "KMC")
            ax.set_xlim(lo, hi)
            ax.set_xlabel(r"$\tau$")
            taus, labs = ([140, 190, 300, 610], list("ABCD")) if k == 0 else ([2900], ["E"])
            if k == 0:
                ax.hlines(lim[0], lo, lo + 150, colors="0.2", linestyles=":", lw=1.0)
            else:
                ax.hlines(lim[1], hi - 1200, hi, colors="0.2", linestyles=":", lw=1.0)
            top = ax.secondary_xaxis("top")
            top.set_xticks(taus)
            top.set_xticklabels(labs)
            top.tick_params(direction="in", length=3)
            lab = top.get_xticklabels()
            for j in range(len(lab) - 1):
                if (taus[j + 1] - taus[j]) / (hi - lo) < 0.03:
                    lab[j].set_ha("right")
            ax.tick_params(top=False, which="both")
            if k == 0:
                ax.set_ylabel(r"$\bar\Delta$ (particles)")
            ax.text(-0.03, 1.02, f"({'ab'[k]})", transform=ax.transAxes, ha="right", va="bottom",
                    fontsize=10)
        axs[0].set_ylim(0, 75)
        axs[1].set_ylim(0, max(30.0, float(np.max(y[tau >= 2000] + e[tau >= 2000])) * 1.15))
        save9(fig, D9, "TD4_kmc_spread_vs_tau_N200_YYfig4.png")


def td6():
    """[YY] Fig. 6: spread / N against tau / N for N = 50 ... 400."""
    head, d = table(os.path.join(D9, "data", "TD6_spread_scaled.csv"))
    Ns = (50, 100, 200, 300, 400)
    styles = ["-", "--", "-.", ":", (0, (5, 1))]
    with plt.rc_context(LRC):
        fig, ax = plt.subplots(figsize=(5.4, 3.0), layout="constrained")
        for k, N in enumerate(Ns):
            m = num(d, "N") == N
            x, y, e = num(d, "tau")[m] / N, num(d, "spread")[m] / N, etot(d, "spread")[m] / N
            c = V(0.9 * k / (len(Ns) - 1))
            ax.fill_between(x, y - e, y + e, color=c, alpha=0.25, lw=0)
            ax.plot(x, y, ls=styles[k], lw=1.1, color=c, label=rf"$N = {N}$")
        ax.set_xlim(0, 10)
        ax.set_ylim(0, None)
        ax.set_xlabel(r"$\tau/N$")
        ax.set_ylabel(r"$\bar\Delta/N$")
        fig.legend(*ax.get_legend_handles_labels(), loc="outside right upper", handlelength=2.6)
        save9(fig, D9, "TD6_kmc_spread_scaled_N50-400_YYfig6.png")


def td8():
    """[YY] Fig. 8: one-lobe area |A1|/N^2 against tau/N, (a) 0-50, (b) 0-8."""
    head, d = table(os.path.join(D9, "data", "TD8_area_N200.csv"))
    with plt.rc_context(LRC):
        fig, axs = plt.subplots(1, 2, figsize=(7.0, 3.2), layout="constrained")
        for p, (ax, hi) in enumerate(((axs[0], 50), (axs[1], 8))):
            for k, (db, mk) in enumerate(((0.05, "o"), (0.1, "s"))):
                m = np.abs(num(d, "dbeta") - db) < 1e-12
                x, a, e = num(d, "tau_over_N")[m], num(d, "A_over_N2")[m], num(d, "A_over_N2_err")[m]
                sel = x <= hi
                band9(ax, x[sel], a[sel], e[sel], V(0.15 + 0.55 * k), mk, rf"$\Delta\beta = {db:g}$", ms=2.0)
            ax.set_xlim(0, hi)
            ax.set_xlabel(r"$\tau/N$")
            ax.text(0.0, 1.025, f"({'ab'[p]})", transform=ax.transAxes, ha="left", va="bottom", fontsize=10)
        axs[0].set_ylabel(r"$|A_1|/N^2$ (one lobe)")
        fig.legend(*axs[0].get_legend_handles_labels(), loc="outside lower center", ncol=4)
        save9(fig, D9, "TD8_kmc_area_vs_tau_N200_YYfig8.png")


def tp9():
    """[YY] Fig. 9: leg-normalised P(n1, t) after the pulse, t = 120, 300, 1500, 10 000."""
    head, d = table(os.path.join(D10, "data", "TP9_P_n1_t_N100.csv"))
    ts = ["120", "300", "1500", "10000"]
    with plt.rc_context(LRC):
        fig, ax = plt.subplots(figsize=(5.4, 3.0), layout="constrained")
        for k, t in enumerate(ts):
            m = d["t"] == t
            n, P, e = num(d, "n1")[m], num(d, "P")[m], num(d, "error")[m]
            c = V(0.85 * k / (len(ts) - 1))
            ax.fill_between(n, P - e, P + e, color=c, alpha=0.25, lw=0)
            lab = "10 000" if t == "10000" else t
            ax.plot(n, P, "-", lw=1.2, color=c, label=rf"$t = {lab}$")
        ax.set_xlim(0, 100)
        ax.set_ylim(0, None)
        ax.set_xlabel(r"$n_1$ (particles)")
        ax.set_ylabel(r"$P(n_1, t)$ (leg $n_2 < n_1$)")
        fig.legend(*ax.get_legend_handles_labels(), loc="outside right upper")
        save9(fig, D10, "TP9_kmc_P_n1_t_N100_YYfig9.png")


def tp12():
    """[YY] Fig. 12: floor-subtracted delta1(t), P(n1, inf) from the end of the period (solid)
    and from the static run (dashed); (a) n1 < 50, n1 > 50, (b) all n1; floor dotted."""
    head, d = table(os.path.join(D10, "data", "TP12_delta1_t_N100.csv"))
    styles = {"end": "-", "static": "--"}
    with plt.rc_context(LRC):
        fig, axs = plt.subplots(1, 2, figsize=(7.2, 3.0), layout="constrained")
        for var in ("end", "static"):
            m = d["variant"] == var
            ts = num(d, "t")[m]
            for part, col, lab in (("below50", 0.15, r"$n_1 < 50$"), ("above50", 0.6, r"$n_1 > 50$")):
                axs[0].plot(ts, num(d, f"{part}_raw")[m] - num(d, f"{part}_floor")[m], styles[var],
                            lw=1.1, color=V(col),
                            label=f"{lab}, " + ("end of period" if var == "end" else "static run"))
            axs[1].plot(ts, num(d, "all_raw")[m] - num(d, "all_floor")[m], styles[var], lw=1.1,
                        color=V(0.35), label="end of period" if var == "end" else "static run")
            if var == "end":
                axs[0].plot(ts, num(d, "below50_floor")[m], ":", lw=0.7, color="0.5")
                axs[1].plot(ts, num(d, "all_floor")[m], ":", lw=0.7, color="0.5", label="noise floor")
        for k, ax in enumerate(axs):
            ax.set_xlim(0, 1500)
            ax.set_ylim(0, None)
            ax.set_xlabel(r"$t$")
            ax.text(0.0, 1.025, f"({'ab'[k]})", transform=ax.transAxes, ha="left", va="bottom", fontsize=10)
        axs[0].set_ylabel(r"$\delta_1(t)$ (floor subtracted)")
        fig.legend(*axs[0].get_legend_handles_labels(), loc="outside lower center", ncol=2, fontsize=7)
        save9(fig, D10, "TP12_kmc_delta1_t_N100_YYfig12.png")


ALL = {"te1": te1, "te2": te2, "te4": te4, "te5": te5, "te6": te6,
       "tk1": tk1, "tk2": tk2, "tk3": tk3, "tc1": tc1, "tc2": tc2,
       "tc3": tc3, "tc4": tc4, "tc5": tc5, "tc6": tc6, "tl1": tl1, "tl2": tl2, "tl4": tl4,
       "td4": td4, "td6": td6, "td8": td8, "tp9": tp9, "tp12": tp12}

if __name__ == "__main__":
    for key in sys.argv[1:] or list(ALL):
        ALL[key]()
