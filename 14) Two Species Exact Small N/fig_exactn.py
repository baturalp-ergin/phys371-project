"""fig_exactn.py - stage 14 figures XF1-XF7 (EXACTN_FIGURES.md) from the scan CSVs.
Captions are written from the data into data/fig_captions_exactn.txt, one block per PNG.
  py -3.12 fig_exactn.py            all figures
  py -3.12 fig_exactn.py XF1 XF5    the named ones
The functions between "BEGIN COPY" and "END COPY" are verbatim copies of stage-8 code (marker = real source file and
VERSION); never edit them here.
"""

import os
import sys

for _v in ("OMP_NUM_THREADS", "MKL_NUM_THREADS", "OPENBLAS_NUM_THREADS"):
    os.environ.setdefault(_v, "1")

import numpy as np

import exactn as X

VERSION = "1.0"
HERE = os.path.dirname(os.path.abspath(__file__))
FIGS = os.path.join(HERE, "figures")
CAPTIONS = []

# BEGIN COPY from "8) Two Species Large N/fig_largeN.py" v1.1, function PRES_RC; do not edit here
PRES_RC = {"font.size": 9, "axes.labelsize": 10, "xtick.labelsize": 9, "ytick.labelsize": 9,
           "legend.fontsize": 8, "legend.frameon": False, "xtick.direction": "in",
           "ytick.direction": "in", "xtick.top": True, "ytick.right": True,
           "xtick.minor.visible": True, "ytick.minor.visible": True, "axes.linewidth": 0.8,
           "lines.linewidth": 1.2, "savefig.dpi": 300, "figure.dpi": 100,
           "mathtext.fontset": "dejavuserif", "font.family": "DejaVu Serif"}
# END COPY


# BEGIN COPY from "8) Two Species Large N/fig_largeN.py" v1.1, function plt_setup; do not edit here
def plt_setup():
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    plt.rcParams.update(PRES_RC)
    return plt
# END COPY


# BEGIN COPY from "8) Two Species Large N/fig_largeN.py" v1.1, function letter_above; do not edit here
def letter_above(ax, k):
    """Panel letter above the top-left corner of the frame (clear of the tick labels)."""
    ax.text(0.0, 1.025, f"({k})", transform=ax.transAxes, ha="left", va="bottom", fontsize=10)
# END COPY


plt = plt_setup()
import matplotlib  # noqa: E402

NS = (4, 6, 8, 10)


def ncolor(N):
    return matplotlib.colormaps["viridis"]((N - 4) / 7.0)


def save(fig, name, caption):
    os.makedirs(FIGS, exist_ok=True)
    fig.savefig(os.path.join(FIGS, name + ".png"), dpi=300, bbox_inches="tight")
    plt.close(fig)
    CAPTIONS.append(f"{name}.png: {caption}")
    print(f"{name} written")


# =============================================================================

def xf1():
    xs = X.read_csv("XS15_floquet_scan.csv")
    fig, axs = plt.subplots(1, 2, figsize=(7.0, 2.9))
    ext = []
    for N in NS:
        for db, ls in ((0.1, "-"), (0.05, "--")):
            m = (xs["N"] == N) & (xs["dbeta"] == db)
            x = xs["tau_over_N"][m]
            axs[0].plot(x, xs["spread"][m] / N, ls, color=ncolor(N), marker="o", ms=2.2,
                        label=f"N = {N}" if db == 0.1 else None)
            axs[1].plot(x, xs["A1"][m] / N ** 2, ls, color=ncolor(N), marker="o", ms=2.2)
            A = np.abs(xs["A1"][m]) / N ** 2
            j = int(np.argmax(A))
            ext.append(f"N = {N}, Δβ = {db}: Δ̄/N {xs['spread'][m][0] / N:.3f} → {xs['spread'][m][-1] / N:.3f}; "
                       f"A/N² max {A[j]:.2e} at τ/N = {x[j]:.2g}")
    for ax in axs:
        ax.set_xscale("log")
        ax.set_xlabel(r"$\tau/N$")
    axs[0].set_ylabel(r"$\bar\Delta/N$")
    axs[1].set_yscale("symlog", linthresh=1e-5, linscale=0.5)
    axs[1].set_ylabel(r"signed one-lobe area $A_1/N^2$")
    axs[1].axhline(0, color="0.6", lw=0.6)
    zs = X.read_csv("XS15_area_zero.csv")
    for N_, db_, x0 in zip(zs["N"], zs["dbeta"], zs["tau_star_over_N"]):
        axs[1].plot([x0], [0], "|", color=ncolor(int(N_)), ms=9 if db_ == 0.1 else 5, mew=1.5)
        ext.append(f"sign change at τ*/N = {x0:.2f} (N = {int(N_)}, Δβ = {db_})")
    axs[0].plot([], [], "k-", label=r"$\Delta\beta = 0.1$")
    axs[0].plot([], [], "k--", label=r"$\Delta\beta = 0.05$")
    axs[0].legend(ncol=2, fontsize=7, loc="upper center", bbox_to_anchor=(0.5, -0.22))
    letter_above(axs[0], "a")
    letter_above(axs[1], "b")
    fig.tight_layout()
    save(fig, "XF1_exact_spread_area",
         "Exact Floquet spread Δ̄/N (a) and signed one-lobe hysteresis area A1/N² (b, lobe from the first-half crossing; symmetric-log axis, linear below 1e-5; vertical ticks on the zero line: τ* where the loop orientation reverses, long Δβ = 0.1, short 0.05) against τ/N for N = 4, 6, 8, 10; "
         "β0 = 0.275, solid Δβ = 0.1, dashed Δβ = 0.05; half-period map, no noise. " + "; ".join(ext) + ".")


def xf2():
    xs = X.read_csv("XS15_floquet_scan.csv")
    fig, axs = plt.subplots(1, 2, figsize=(7.0, 2.9), sharey=False)
    for ax, N in zip(axs, (6, 8)):
        m = (xs["N"] == N) & (xs["dbeta"] == 0.1)
        x = xs["tau_over_N"][m]
        ax.plot(x, xs["eta2_re"][m], "-", color="k", marker="o", ms=2.5, label=r"$\eta_1$ (real)")
        for j, col in zip(range(3, 7), ("#0072B2", "#D55E00", "#009E73", "#CC79A7")):
            re, im = xs[f"eta{j}_re"][m], xs[f"eta{j}_im"][m]
            mod = np.hypot(re, im)
            cx = np.abs(im) > 1e-9
            ax.plot(x[~cx], np.abs(re[~cx]), "o", color=col, ms=3, label=fr"$|\eta_{j - 1}|$ real")
            ax.plot(x[cx], mod[cx], "o", mfc="none", color=col, ms=3.5, label=fr"$|\eta_{j - 1}|$ complex")
        ax.set_xscale("log")
        ax.set_xlabel(r"$\tau/N$")
        ax.set_ylim(-1.05, 1.05)
        ax.axhline(0, color="0.7", lw=0.6)
        ax.set_ylabel("half-period multiplier")
        letter_above(ax, "a" if N == 6 else "b")
    axs[1].legend(fontsize=6, loc="center left", bbox_to_anchor=(1.02, 0.5))
    fig.tight_layout()
    e = xs["eta2_re"][(xs["N"] == 8) & (xs["dbeta"] == 0.1)]
    save(fig, "XF2_floquet_multipliers",
         "Eigenvalues η of the half-period map H = S exp(L1 τ/2) against τ/N at N = 6 (a) and N = 8 (b), β0 = 0.275, "
         "Δβ = 0.1 (Floquet multipliers μ = η²). Black: the slowest mode η1, real and negative at every τ "
         f"(N = 8: {e[0]:.3f} → {e[-1]:.2e}), i.e. a CP-odd mode reversed by each switch. Coloured: moduli of the next "
         "four η; open symbols mark complex pairs.")


def xf3():
    sp = X.read_csv("XS16_static_spectra.csv")
    fig, ax = plt.subplots(figsize=(3.6, 3.0))
    for beta, mk, col in ((0.275, "o", "k"), (0.2675, "x", "#D55E00")):
        m = (sp["beta"] == beta) & (sp["N"] == 7)
        ax.plot(sp["re"][m], sp["im"][m], mk, color=col, ms=3.5, mfc="none" if mk == "o" else col,
                label=fr"$\beta = {beta}$")
    ax.set_xlabel(r"Re $\lambda$")
    ax.set_ylabel(r"Im $\lambda$")
    ax.legend(loc="upper left")
    m = (sp["beta"] == 0.275) & (sp["N"] == 7)
    lam = sp["re"][m] + 1j * sp["im"][m]
    fc = X.first_complex(lam)
    fig.tight_layout()
    save(fig, "XF3_static_spectrum",
         "Slowest 40 eigenvalues of the static generator at N = 7, β1 = β2 = 0.275 (circles) and 0.2675 (crosses). "
         f"The two slowest non-zero modes are real (E1 = {-lam[1].real:.4f}, E2 = {-lam[2].real:.4f} at 0.275); the "
         f"first complex pair is mode {fc[0]}: γ = {fc[1]:.4f}, ω = {fc[2]:.4f}, Q = ω/γ = {fc[3]:.2f}.")


def xf4():
    p = X.read_csv("XS16_pulse.csv")
    fig, axs = plt.subplots(1, 2, figsize=(7.0, 2.8))
    for N in (6, 7, 8):
        m = p["N"] == N
        axs[0].plot(p["t"][m], p["dn1"][m], color=ncolor(N), label=f"N = {N}")
    m = p["N"] == 7
    axs[1].plot(p["t"][m], p["dn1"][m], "k-", label="total")
    axs[1].plot(p["t"][m], p["dn1_real_modes"][m], "-", color="#0072B2", label="real modes")
    axs[1].plot(p["t"][m], p["dn1_complex_modes"][m], "-", color="#D55E00", label="complex modes")
    for ax in axs:
        ax.set_xlabel(r"$t$ after the pulse")
        ax.axhline(0, color="0.7", lw=0.6)
    axs[0].set_ylabel(r"$\langle n_1\rangle(t)-\langle n_1\rangle_\infty$")
    axs[0].legend()
    axs[1].legend()
    letter_above(axs[0], "a")
    letter_above(axs[1], "b")
    fig.tight_layout()
    cx = np.max(np.abs(p["dn1_complex_modes"][m])) / np.max(np.abs(p["dn1"][m]))
    save(fig, "XF4_pulse_response",
         "Exact relaxation after a pulse (static state at β = 0.2675, then β1 = 0.535 for Δt = 10, then relaxation at "
         "0.2675; t from the end of the pulse). (a) ⟨n1⟩(t) − ⟨n1⟩∞ for N = 6, 7, 8. (b) N = 7 split into the "
         f"contributions of real and complex eigenmodes; the complex modes reach {cx:.1%} of the peak deviation.")


def xf5():
    f = X.read_csv("XS17_flux_N10.csv")
    N = 10
    S = N + 2
    P = f["p"].reshape(S, S)
    K1 = f["K1"].reshape(S, S)
    K2 = f["K2"].reshape(S, S)
    om = f["omega"].reshape(S, S)
    fig, axs = plt.subplots(1, 2, figsize=(7.2, 3.3))
    n1, n2 = np.meshgrid(np.arange(S), np.arange(S), indexing="ij")
    valid = n1 + n2 <= N
    Pm = np.where(valid, P, np.nan)
    im0 = axs[0].pcolormesh(np.arange(S + 1) - 0.5, np.arange(S + 1) - 0.5, Pm.T, cmap="Greys", shading="flat")
    # arrows at the bond midpoints: K1 at (n1 + 1/2, n2), K2 at (n1, n2 + 1/2)
    sc = np.max(np.abs(np.concatenate([K1.ravel(), K2.ravel()])))
    m1 = valid & (n1 + 1 + n2 <= N)
    m2 = valid & (n1 + n2 + 1 <= N)
    axs[0].quiver(n1[m1] + 0.5, n2[m1], K1[m1], 0 * K1[m1], color="#D55E00", angles="xy", scale_units="xy",
                  scale=sc / 0.9, width=0.006)
    axs[0].quiver(n1[m2], n2[m2] + 0.5, 0 * K2[m2], K2[m2], color="#D55E00", angles="xy", scale_units="xy",
                  scale=sc / 0.9, width=0.006)
    fig.colorbar(im0, ax=axs[0], label=r"$P(n_1,n_2)$")
    vmax = np.max(np.abs(om))
    omm = np.where(n1 + n2 + 2 <= N, om, np.nan)
    im1 = axs[1].pcolormesh(np.arange(S + 1), np.arange(S + 1), omm.T, cmap="RdBu_r", vmin=-vmax, vmax=vmax,
                            shading="flat")
    fig.colorbar(im1, ax=axs[1], label=r"curl $\omega$ (per unit time)")
    for ax in axs:
        ax.set_xlabel(r"$n_1$")
        ax.set_ylabel(r"$n_2$")
        ax.set_aspect("equal")
        ax.set_xlim(-0.5, N + 0.5)
        ax.set_ylim(-0.5, N + 0.5)
    letter_above(axs[0], "a")
    letter_above(axs[1], "b")
    fig.tight_layout()
    s = X.read_csv("XS17_flux_summary.csv")
    k = (s["beta"] == 0.275) & (s["N"] == 10)
    save(fig, "XF5_flux_field_N10",
         "Exact stationary probability currents in the (n1, n2) plane, N = 10, β1 = β2 = 0.275. (a) P(n1, n2) (grey) "
         "and the net currents K1, K2 on the bonds (arrows, common scale, max |K| = "
         f"{sc:.2e}). (b) Curl ω of each plaquette (lower-left corner at the coloured square), CP-antisymmetric: "
         f"leg-1 circulation Γ1 = {s['leg1'][k][0]:.3e}, leg 2 Γ2 = {s['leg2'][k][0]:.3e}, corner {s['corner'][k][0]:.1e}.")


def xf6():
    s = X.read_csv("XS17_flux_summary.csv")
    m = s["beta"] == 0.275
    N, g1, pk = s["N"][m], np.abs(s["leg1"][m]), s["peak"][m]
    sel = N >= 6
    sl, ic = np.polyfit(np.log(N[sel]), np.log(g1[sel]), 1)
    ps, pc = np.polyfit(np.log(N[sel]), np.log(pk[sel]), 1)
    fig, ax = plt.subplots(figsize=(3.8, 3.0))
    ax.plot(N, g1, "o", color="k", label=r"exact $|\Gamma_1|$")
    ax.plot(N, pk, "s", color="#0072B2", mfc="none", label=r"exact peak $|\omega|$")
    xx = np.linspace(4, 60, 100)
    ax.plot(xx, np.exp(ic) * xx ** sl, "k:", lw=0.9)
    ax.plot(xx, np.exp(pc) * xx ** ps, ":", color="#0072B2", lw=0.9)
    ax.errorbar([50], [2.22e-4], yerr=None, fmt="D", color="#D55E00", label=r"KMC $|\Gamma_1|$, N = 50")
    ax.fill_between([48.5, 51.5], 2.02e-4, 2.42e-4, color="#D55E00", alpha=0.3, lw=0)
    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.set_xlabel(r"$N$")
    ax.set_ylabel("circulation (per unit time)")
    ax.legend(fontsize=7)
    fig.tight_layout()
    save(fig, "XF6_circulation_vs_N",
         f"Leg-1 circulation |Γ1| and peak plaquette curl of the exact stationary currents against N, β = 0.275 "
         f"(N = 4–10); dotted: power laws fitted on N = 6–10, |Γ1| ∝ N^{sl:.2f}, peak ∝ N^{ps:.2f}, extrapolated "
         f"|Γ1|(50) = {np.exp(ic) * 50 ** sl:.2e}. Diamond with band: stage-13 KMC at N = 50, 2.22e-4 ± 2.0e-5.")


def xf7():
    t = X.read_csv("XS38_three_state.csv")
    fig, axs = plt.subplots(1, 2, figsize=(7.0, 2.9))
    for N in (6, 8, 10):
        m = (t["N"] == N) & (t["dbeta"] == 0.1)
        x = t["tau_over_N"][m]
        c = ncolor(N)
        axs[0].plot(x, t["exact_amp"][m] / N, "o", color=c, ms=3, label=f"exact N = {N}")
        axs[0].plot(x, t["spec_amp"][m] / N, "-", color=c)
        axs[0].plot(x, t["flux_amp"][m] / N, ":", color=c)
        axs[1].plot(x, t["exact_phase"][m], "o", color=c, ms=3)
        axs[1].plot(x, t["spec_phase"][m], "-", color=c)
        axs[1].plot(x, t["flux_phase"][m], ":", color=c)
    axs[0].plot([], [], "k-", label="3-state, spectral")
    axs[0].plot([], [], "k:", label="3-state, flux")
    for ax in axs:
        ax.set_xscale("log")
        ax.set_xlabel(r"$\tau/N$")
    axs[0].set_ylabel(r"$|\hat d_1|/N$")
    axs[1].set_ylabel(r"phase lag $\varphi$ (rad)")
    axs[0].legend(fontsize=7)
    letter_above(axs[0], "a")
    letter_above(axs[1], "b")
    fig.tight_layout()
    save(fig, "XF7_three_state_model",
         "First harmonic of ⟨d⟩(t), d = n1 − n2, under the square-wave drive (β0 = 0.275, Δβ = 0.1): amplitude |d̂1|/N "
         "(a) and lag φ behind s(t) (b) against τ/N. Symbols: exact chain (N = 6, 8, 10); solid: three-state model "
         "(leg 1, corner, leg 2; cut |d| = 0.2N) with spectral lumping (weights and slowest rate exact); dotted: flux lumping.")


FIGURES = {"XF1": xf1, "XF2": xf2, "XF3": xf3, "XF4": xf4, "XF5": xf5, "XF6": xf6, "XF7": xf7}

if __name__ == "__main__":
    names = sys.argv[1:] or list(FIGURES)
    for n in names:
        FIGURES[n]()
    path = os.path.join(X.DATA, "fig_captions_exactn.txt")
    old = {}
    if os.path.exists(path):
        with open(path, encoding="utf-8") as f:
            for line in f:
                if ".png: " in line:
                    old[line.split(".png: ")[0]] = line.rstrip("\n")
    for c in CAPTIONS:
        old[c.split(".png: ")[0]] = c
    with open(path, "w", encoding="utf-8") as f:
        f.write(f"# fig_exactn.py v{VERSION}: captions written from the data\n")
        for k in sorted(old):
            f.write(old[k] + "\n")
