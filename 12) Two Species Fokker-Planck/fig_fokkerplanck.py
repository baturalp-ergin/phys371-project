"""fig_fokkerplanck.py - stage 12 figures ([FPF]): TF1-TF6, VF1, VF2.

Step 1 (v0.1): only the copied stage-8 figure helpers, so that test F33 covers every copy.
Step 2 (v0.2): TF1 (landscape) and TF2 (Kramers-Moyal coefficients).
Step 3 (v0.3): TF3 (walker), TF4 (spread), TF5 (area and loops), TF6 (thesis model) with its overlay check, VF1, VF2.
Captions are written from the data into data/fig_summary_fokkerplanck.txt, one line per PNG.

  python fig_fokkerplanck.py            all figures of this version
  python fig_fokkerplanck.py TF4 VF2    the named ones (TF6 also writes the _check overlay)
The functions between "BEGIN COPY" and "END COPY" are verbatim copies of stage-8 code (marker =
real source file and VERSION; test F33): never edit them here.
"""

import math
import os
import sys

import numpy as np

import fokkerplanck as FP

VERSION = "0.3"
HERE = os.path.dirname(os.path.abspath(__file__))
FIGS = os.path.join(HERE, "figures")


# =============================================================================
# Copied verbatim from stage 8 (project rules folder rules; test F33)
# =============================================================================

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


# BEGIN COPY from "8) Two Species Large N/fig_largeN.py" v1.1, function letter; do not edit here
def letter(ax, k, dx=-0.02):
    ax.text(dx, 1.02, f"({k})", transform=ax.transAxes, ha="right", va="bottom", fontsize=10)
# END COPY


# BEGIN COPY from "8) Two Species Large N/fig_largeN.py" v1.1, function letter_above; do not edit here
def letter_above(ax, k):
    """Panel letter above the top-left corner of the frame (clear of the tick labels)."""
    ax.text(0.0, 1.025, f"({k})", transform=ax.transAxes, ha="left", va="bottom", fontsize=10)
# END COPY


# BEGIN COPY from "8) Two Species Large N/fig_largeN.py" v1.1, function mpl_color; do not edit here
def mpl_color(v):
    import matplotlib
    return matplotlib.colormaps["viridis"](v)
# END COPY


# =============================================================================
# Common
# =============================================================================

CAPTIONS = {}
# Stage-11 colour code (KMC light green markers, exact black, CP vermillion); the KM model / Fokker-Planck
# line is blue (new in stage 12)
C_MF, C_KMC, C_CP, C_FP = mpl_color(0.15), mpl_color(0.85), "#D55E00", "#0072B2"
BAND = 0.25


def caption(png, text):
    CAPTIONS[os.path.basename(png)] = text


def save(fig, name):
    os.makedirs(os.path.dirname(name), exist_ok=True)
    fig.savefig(name, bbox_inches="tight", pad_inches=0.03)
    return name


def write_captions():
    path = os.path.join(FP.DATA, "fig_summary_fokkerplanck.txt")
    old = {}
    if os.path.exists(path):
        with open(path, encoding="utf-8") as f:
            for line in f:
                if ": " in line and not line.startswith("#"):
                    k, v = line.rstrip("\n").split(": ", 1)
                    old[k] = v
    old.update(CAPTIONS)
    with open(path, "w", encoding="utf-8", newline="\n") as f:
        f.write(f"# fig_fokkerplanck.py {VERSION} (fokkerplanck.py {FP.VERSION}): one line per PNG\n")
        for k in sorted(old):
            f.write(f"{k}: {old[k]}\n")


_S2 = {}


def S2():
    if not _S2:
        _S2.update(FP.step2())
    return _S2


def kmc_series(ax, x, y, e, color, marker, label, every=4, ms=2.6, filled=True):
    """KMC: light band over every point, markers on every `every`-th point (figure standard)."""
    ok = np.isfinite(y)
    ax.fill_between(x, np.where(ok, y - e, np.nan), np.where(ok, y + e, np.nan), color=color, alpha=BAND, lw=0)
    k = np.nonzero(ok)[0][::every]
    ax.plot(x[k], y[k], marker, color=color, ms=ms, mfc=color if filled else "white", mew=0.7, ls="none", label=label)


# =============================================================================
# TF1 - effective potential landscape (E39; F37, F38)
# =============================================================================

def fig_tf1(plt):
    s = S2()
    N = FP.N_FK
    d = np.arange(-N, N + 1)
    x = d / N
    fig, axs = plt.subplots(1, 2, figsize=(7.0, 2.9), layout="constrained")
    ax = axs[0]
    styles = {0.265: ("o", mpl_color(0.15)), 0.275: ("s", mpl_color(0.5)), 0.285: ("^", mpl_color(0.85))}
    info = []
    for b in FP.R1_BETAS:
        P, E, _, n = s["r1"][b]
        U, Ue = FP.neg_log(P, E)
        mk, col = styles[b]
        kmc_series(ax, x, U, Ue, col, mk, f"$\\beta$ = {b:g}")
        um = int(np.nanargmin(np.where(d > 0, U, np.nan)))
        info.append(f"beta = {b:g}: U(0) - U_min = {U[N]:.2f}, minimum at d = +-{abs(d[um])} "
                    f"(d/N = {abs(d[um]) / N:.3f}), U = {np.nanmax(U):.1f} at the last sampled d = {d[np.isfinite(U)].max()}")
    ax.set_xlabel("$d/N = (n_1 - n_2)/N$")
    ax.set_ylabel("$U(d) = -\\ln P(d)$")
    ax.set_xlim(-1, 1)
    ax.set_ylim(-0.3, 10)
    ax.legend(loc="center", handletextpad=0.3)
    letter_above(ax, "a")
    ax = axs[1]
    P, E, _, n8 = s["r1"][0.275]
    U, Ue = FP.neg_log(P, E)
    kmc_series(ax, x, U, Ue, C_KMC, "s", "static (R1)")
    tilt = []
    for (lab, b1, b2, db, kind), mk in zip(FP.RELAX_SETS["FK2"], ("o", "D")):
        Pt, Et, nr = s["fk2"][lab]
        Ut, Uet = FP.neg_log(Pt, Et)
        kmc_series(ax, x, Ut, Uet, mpl_color(0.15) if db == 0.1 else mpl_color(0.45), mk,
                   f"$\\beta_1, \\beta_2$ = {b1:g}, {b2:g}", every=2, filled=False)
        tilt.append(f"({b1:g}, {b2:g}): minimum at d = {d[np.nanargmin(Ut)]}, mean d = {Pt @ d:.1f}, sampled d = "
                    f"{d[np.isfinite(Ut)].min()}..{d[np.isfinite(Ut)].max()} ({nr} runs)")
    A0, B0, Ae, _ = s["st"]["0"]
    Phi, Phe = FP.quasi_potential(A0, B0, Ae)
    U1, _ = FP.neg_log(s["P_fk1"], s["E_fk1"])
    sel = np.isfinite(U1) & (s["P_fk1"] > 1e-5)
    off = np.mean(U1[sel] - Phi[sel])
    ax.plot(x, Phi + off - np.nanmin(Phi + off), color=C_FP, lw=1.1, label="$\\Phi$ (KM, FK1)")
    ax.set_xlabel("$d/N$")
    ax.set_ylabel("$U(d)$")
    ax.set_xlim(-1, 1)
    ax.set_ylim(-0.3, 10)
    ax.legend(loc="upper left", bbox_to_anchor=(0.15, 1.0), handletextpad=0.3)
    letter_above(ax, "b")
    png = save(fig, os.path.join(FIGS, "TF1_potential_landscape_N200.png"))
    plt.close(fig)
    r = U1[sel] - Phi[sel] - off
    caption(png, "TF1. Effective potential landscape of d = n1 - n2, N = 200, alpha = delta = 1. (a) U(d) = -ln P(d) "
            f"(shifted to min 0) from the stage-8 R1 runs (p(n1, n2) projected on d, {s['r1'][0.275][3]} seeds x 2e7 each, "
            "band +-1 sigma seed scatter, markers on every 4th d): " + "; ".join(info) + ". The wells deepen below "
            "beta = 0.275 and vanish above; at 0.275 the landscape is flat (U varies by "
            f"{np.nanmax(U[np.abs(d) <= 100]) - np.nanmin(U[np.abs(d) <= 100]):.2f} over |d| <= 100). (b) beta0 = 0.275: the "
            f"static U (R1, green squares) and the tilted U of the first-half rates (FK2, samples t >= {FP.FK2_LATE_T:g} of "
            f"the runs started from {' and '.join(FP.FK2_LATE_INITS)}, open markers): " + "; ".join(tilt) + ". Line: the "
            "quasi-potential Phi(d) = -int A0/B0 dd + ln B0 of the Kramers-Moyal coefficients of FK1 (shifted by the mean "
            f"difference to -ln P_FK1); rms difference from -ln P_FK1 {np.sqrt(np.mean(r ** 2)):.3f}, max {np.max(np.abs(r)):.3f} "
            "(F37, F38).")


# =============================================================================
# TF2 - Kramers-Moyal drift and diffusion (C.3; F14, F18, F20)
# =============================================================================

def fig_tf2(plt):
    s = S2()
    N = FP.N_FK
    c = s["centre"]
    x = c / N
    km = s["km"]
    pl = s["plateaus"]
    w = FP.dwt_leg(pl["rho_minus"][0], pl["rho_plus"][0])
    fig, axs = plt.subplots(1, 3, figsize=(7.2, 2.5), layout="constrained")
    ax = axs[0]
    for lab, col, mk, name in (("0", C_KMC, "s", "$A_0$ (static)"), ("b0.1", mpl_color(0.15), "o", "$A_b$ ($\\Delta\\beta$ = 0.1)")):
        est = km[lab][0]
        g = est["n"][0] >= FP.MIN_SAMPLES
        kmc_series(ax, x, np.where(g, est["A"], np.nan), est["A_err"], col, mk, name, every=3)
    # DWT on the legs (shock inside the system), both CP images
    xin = np.interp(c, np.arange(-N, N + 1), np.nan_to_num(s["x_in"], nan=-1.0))
    leg = (c > 0) & (xin > 0) & (km["0"][0]["n"][0] >= FP.MIN_SAMPLES)
    lo, hi = c[leg].min() / N, c[leg].max() / N
    Ab = w["drho"] * FP.V_QS[0.1]
    for sg in (1, -1):
        ax.plot(sg * np.array([lo, hi]), [sg * w["A"]] * 2, ls="--", lw=0.7, color="black")
        ax.plot(sg * np.array([lo, hi]), [Ab] * 2 if sg > 0 else [np.nan] * 2, ls="--", lw=0.7, color=mpl_color(0.15))
    ax.axhline(0, color="0.6", lw=0.5)
    ax.set_xlabel("$d/N$")
    ax.set_ylabel("drift $A(d)$ (particles / time)")
    ax.set_xlim(-1, 1)
    ax.legend(loc="lower left", handletextpad=0.2)
    letter_above(ax, "a")
    ax = axs[1]
    est = km["0"][0]
    g = est["n"][0] >= FP.MIN_SAMPLES
    kmc_series(ax, x, np.where(g, est["B"], np.nan), est["B_err"], C_KMC, "s", "$B_0$ (static)", every=3)
    for sg in (1, -1):
        ax.plot(sg * np.array([lo, hi]), [w["B"]] * 2, ls="--", lw=0.7, color="black", label="DWT" if sg > 0 else None)
    ax.set_xlabel("$d/N$")
    ax.set_ylabel("diffusion $B(d)$ (particles$^2$ / time)")
    ax.set_xlim(-1, 1)
    ax.set_ylim(0, 0.42)
    ax.legend(loc="center", handletextpad=0.2)
    letter_above(ax, "b")
    ax = axs[2]
    A0 = km["0"][0]["A"]
    A0e = km["0"][0]["A_err"]
    rows = []
    for lab, col, mk, name in (("b0.1", mpl_color(0.15), "o", "$\\delta A_b$"), ("R0.1", C_CP, "v", "$\\delta A_R$"),
                               ("L0.1", C_FP, "^", "$\\delta A_L$")):
        est = km[lab][0]
        g = (est["n"][0] >= FP.MIN_SAMPLES) & (km["0"][0]["n"][0] >= FP.MIN_SAMPLES)
        dA = np.where(g, est["A"] - A0, np.nan)
        kmc_series(ax, x, dA, np.hypot(est["A_err"], A0e), col, mk, name, every=3, filled=(lab == "b0.1"))
    g = np.all([(km[l][0]["n"][0] >= FP.MIN_SAMPLES) for l in ("0", "b0.1", "R0.1", "L0.1")], axis=0)
    dsum = np.where(g, km["R0.1"][0]["A"] + km["L0.1"][0]["A"] - 2 * A0, np.nan)
    ax.plot(x, dsum, color="black", lw=0.8, label="$\\delta A_R + \\delta A_L$")
    ax.axhline(0, color="0.6", lw=0.5)
    ax.set_xlabel("$d/N$")
    ax.set_ylabel("$\\delta A(d)$ (particles / time)")
    ax.set_xlim(-1, 1)
    ax.legend(loc="upper right", handletextpad=0.2, ncol=2, columnspacing=0.8)
    letter_above(ax, "c")
    png = save(fig, os.path.join(FIGS, "TF2_km_coefficients_N200.png"))
    plt.close(fig)
    # lag summary (F14): median relative slope of B per unit lag and of A on the leg
    lagtxt = []
    for lab in ("0", "b0.1"):
        e = km[lab][0]
        gg = e["n"][0] >= FP.MIN_SAMPLES
        lagtxt.append(f"{lab if lab != '0' else 'static'}: B(lag 1, 2, 4, 8)/B(0) medians "
                      + ", ".join(f"{np.median(e['B_lag'][i][gg] / e['B'][gg]):.3f}" for i in range(len(FP.LAGS)))
                      + f"; A(lag 8) - A(0) rms {np.sqrt(np.nanmean((e['A_lag'][3][gg] - e['A'][gg]) ** 2)):.4f}")
    dA_b = km["b0.1"][0]["A"][g] - A0[g]
    rel = math.sqrt(np.mean((dsum[g] - dA_b) ** 2) / np.mean(dA_b ** 2))
    n_runs = {lab: km[lab][0]["runs"] for lab in km}
    caption(png, "TF2. Kramers-Moyal drift A(d) and diffusion B(d) of d = n1 - n2, N = 200, beta0 = 0.275 (C.3): increments "
            "of the KMC d series at lags 1, 2, 4, 8, conditioned on d in CP-symmetric bins of width 2, extrapolated to lag 0 "
            f"by a linear fit over lags 1-4; bands +-1 sigma bootstrap ({FP.N_BOOT}) over seeds (FK1, {n_runs['0']} x 2e6) or "
            f"runs (FK2/FK3, {n_runs['b0.1']} per set, T = 4000 after t = 100); bins with < {FP.MIN_SAMPLES} lag-1 samples "
            "not drawn. (a) A0 (static rates, green squares) and A_b (first-half rates 0.175, 0.375, dark circles); dashed: "
            f"domain-wall theory on the legs (shock inside the system, d/N = {lo:.3f}..{hi:.3f}): static A_DWT = -drho V = "
            f"{w['A']:+.4f} (V = 1 - rho- - rho+ = {w['V']:+.4f}, black) and driven drho V_QS = {Ab:+.4f} (V_QS = 0.17646, "
            f"[MF] Part F, dark); measured A_b on the leg {np.mean(km['b0.1'][0]['A'][leg]):+.4f}. (b) B0 with the DWT value "
            f"drho^2 D = {w['B']:.4f} (D = (J_L + J_R)/(2 drho) = {w['D']:.4f}; plateaus rho- = {pl['rho_minus'][0]:.4f}, rho+ = "
            f"{pl['rho_plus'][0]:.4f} from FK1); B0 on the leg {np.mean(km['0'][0]['B'][leg]):.4f}, "
            f"{np.mean(km['0'][0]['B'][leg]) / w['B']:.2f} times the DWT value. (c) Response of the drift to the rates, dbeta = 0.1: "
            "dA_b = A(0.175, 0.375) - A0 (filled), dA_R = A(0.175, 0.275) - A0 and dA_L = A(0.275, 0.375) - A0 (open), line: "
            f"dA_R + dA_L; rms relative difference from dA_b {rel:.2f} (F20). Lag dependence (F14): " + "; ".join(lagtxt) + ".")


# =============================================================================
# Step 3 figures: TF3 walker, TF4 spread, TF5 hysteresis, TF6 thesis model, VF1, VF2
# =============================================================================

# model colours: C0 blue, C1 orange; micro solid, coarse dashed (user decision 2, STOP 2)
C_C0, C_C1 = "#0072B2", "#E69F00"
LS = {"micro": "-", "coarse": "--"}
MODEL_COL = {"C0": C_C0, "C1": C_C1}


def read_csv(name, skip="#"):
    with open(os.path.join(FP.DATA, name), encoding="utf-8") as f:
        lines = [ln for ln in f if not ln.startswith(skip)]
    return np.genfromtxt(lines, delimiter=",", names=True, dtype=None, encoding="utf-8")


def fc_curves():
    return FP.read_fc()


# --- TF3 ----------------------------------------------------------------------------------------------------

def fig_tf3(plt):
    d = read_csv("TF3_walker.csv")
    c = read_csv("TF3b_walker_continuum.csv")
    N, L = FP.N_FK, FP.WALKER_L
    fig, axs = plt.subplots(1, 2, figsize=(7.0, 2.9), layout="constrained")
    ax = axs[0]
    cols = {0.17646: mpl_color(0.15), 0.07309: mpl_color(0.55)}
    txt = []
    for v, col in cols.items():
        m = d["v"] == v
        o = np.argsort(d["tau_over_N"][m])
        tN, amp = d["tau_over_N"][m][o], d["amplitude"][m][o] / N
        ax.plot(tN, amp, color=col, lw=1.2, label=f"$v$ = {v:.3f}")
        plateau = amp[-1]
        t50 = float(np.interp(0.5 * plateau, amp, tN))
        t95 = float(np.interp(0.95 * plateau, amp, tN))
        mono = bool(np.all(np.diff(amp) > -1e-12))
        txt.append(f"v = {v}: amplitude/N rises monotonically = {mono} from {amp[0]:.4f} (tau/N = {tN[0]:g}) to {plateau:.4f} (tau/N = {tN[-1]:g}); "
                   f"half the plateau at tau/N = {t50:.2f}, 95 % at {t95:.2f}; 2/v = {2 / v:.2f}")
        if v == 0.17646:      # the continuum file (TF3b) holds v = 0.17646 only
            cc = c[(c["L"] == L)]
            ax.plot(cc["tau_over_N"], cc["amp_continuum"] / N, "o", color=col, ms=3.6, mfc="white", mew=0.8)
    ax.plot([], [], "o", color="0.3", ms=3.6, mfc="white", mew=0.8, label="continuum")
    ax.set_xscale("log")
    ax.set_xlabel("$\\tau/N$")
    ax.set_ylabel("amplitude of $\\langle x\\rangle$ / $N$")
    ax.set_ylim(0, 1.05)
    ax.legend(loc="upper left", handletextpad=0.3)
    letter_above(ax, "a")
    ax = axs[1]
    for tN, ls in ((1.0, ":"), (5.0, "--"), (20.0, "-")):
        r = FP.walker_periodic(L, FP.WALKER_D, 0.17646, tN * N)
        ax.plot(np.arange(FP.K_PHASE) / FP.K_PHASE, r["xs"] / N, ls=ls, color=mpl_color(0.15), label=f"$\\tau/N$ = {tN:g}")
    ax.set_xlabel("$t/\\tau$")
    ax.set_ylabel("$\\langle x\\rangle / N$")
    ax.set_xlim(0, 1)
    ax.legend(loc="lower center", handletextpad=0.3)
    letter_above(ax, "b")
    png = save(fig, os.path.join(FIGS, "TF3_driven_walker.png"))
    plt.close(fig)
    xcheck = []
    for v in (0.17646, 0.07309):
        for tN in (1.0, 5.0, 20.0):
            m = (d["v"] == v) & (np.abs(d["tau_over_N"] - tN) < 1e-9)
            if m.any():
                xcheck.append(f"v = {v:g}, tau/N = {tN:g}: {d['amplitude'][m][0]:.4f}")
    caption(png, "TF3. Driven walker in a box (E42): sites 0 ... L = 200, hop rates D +- v s(t)/2, D = 0.4855, reflecting ends, periodic "
            "state by the dense one-period map. (a) Amplitude (max - min) of <x>(t_i) over N, against tau/N, v = 0.17646 and 0.07309 "
            "(lines: the discrete walker; open circles: the continuum limit, lattice refinement m = 1, 2, 4 with a 3-term extrapolation, "
            "L = 200, v = 0.17646 only). " + "; ".join(txt) + ". No resonance-like structure. Part F check "
            "(independent prototype, [FP] F): " + "; ".join(xcheck) + " (test F7: differences <= 1e-3). (b) <x>(t)/N over one period, v = 0.17646, "
            "tau/N = 1 (dotted), 5 (dashed), 20 (solid).")


# --- TF4 ----------------------------------------------------------------------------------------------------

def model_legend(ax, loc):
    from matplotlib.lines import Line2D
    h = [Line2D([], [], color=C_C0, lw=1.2, label="C0"), Line2D([], [], color=C_C1, lw=1.2, label="C1"),
         Line2D([], [], color="0.3", ls="-", lw=1.2, label="micro"), Line2D([], [], color="0.3", ls="--", lw=1.2, label="coarse")]
    return ax.legend(handles=h, loc=loc, ncol=2, handletextpad=0.4, columnspacing=0.8)


def fig_tf4(plt):
    fc = fc_curves()
    N = FP.N_FK
    fig, axs = plt.subplots(1, 2, figsize=(7.2, 3.0), layout="constrained")
    txt = []
    for ax, db, k in zip(axs, (0.1, 0.05), "ab"):
        ref = FP.kmc_spread_area(db)
        ok = ref["tN"] >= 0.01
        e = ref["spread_err"] / N
        ax.fill_between(ref["tN"][ok], (ref["spread"] - ref["spread_err"])[ok] / N, (ref["spread"] + ref["spread_err"])[ok] / N,
                        color=C_KMC, alpha=BAND, lw=0)
        ax.plot(ref["tN"][ok], ref["spread"][ok] / N, "s", color=C_KMC, ms=2.4, ls="none")
        for model in ("C0", "C1"):
            for v in FP.VARIANTS:
                d = fc[(v, str(db), model)]
                ax.plot(d["tau_over_N"], d["spread_over_N"], ls=LS[v], color=MODEL_COL[model], lw=1.1)
        ax.set_xscale("log")
        ax.set_xlim(0.1, 50)
        ax.set_xlabel("$\\tau/N$")
        ax.set_ylabel("$\\bar\\Delta/N$")
        ax.set_ylim(0, 0.38)
        letter_above(ax, k)
        if db == 0.1:
            top = ax.secondary_xaxis("top")
            top.set_xticks([v[1] for v in FP.LETTERS.values()], list(FP.LETTERS))
            top.tick_params(labelsize=8)
            model_legend(ax, "lower right")
        txt.append(db)
    png = save(fig, os.path.join(FIGS, "TF4_spread_vs_tau_N200.png"))
    plt.close(fig)
    parts = []
    for db in (0.1, 0.05):
        ref = FP.kmc_spread_area(db)
        rext = FP.extrema_list(ref["tN"], ref["spread"], 3.0)
        parts.append(f"dbeta = {db}: KMC (stage-9 TD4/TD8, band +-1 sigma jackknife over blocks) extrema (tau/N, Delta-bar): "
                     + ", ".join(f"{e[2]} {e[0]:.2f}/{e[1]:.1f}" for e in rext) + f"; static limit {ref['spread'][0]:.1f} (tau = {ref['tau'][0]:g}), "
                     f"tau = 1e4: {ref['spread'][-1]:.1f}")
        for model in ("C0", "C1"):
            for v in FP.VARIANTS:
                d = fc[(v, str(db), model)]
                ext = FP.extrema_list(d["tau_over_N"], d["spread"], 1.0)
                mod = np.interp(ref["tN"], d["tau_over_N"], d["spread"])
                rms = float(np.sqrt(np.mean((mod - ref["spread"]) ** 2)))
                parts.append(f"{model} {v}: range {d['spread'].min():.1f} ... {d['spread'].max():.1f}, rms difference to KMC {rms:.1f}, extrema "
                             + (", ".join(f"{e[2]} {e[0]:.2f}/{e[1]:.1f}" for e in ext[:6]) or "none")
                             + (f" (+ {len(ext) - 6} more, prominence >= 1)" if len(ext) > 6 else ""))
    caption(png, "TF4. Spread of n1, n2 over one period (project rules section 2), Delta-bar/N, against tau/N, N = 200, beta0 = 0.275. (a) "
            "dbeta = 0.1, (b) dbeta = 0.05. Light green markers with band: KMC (stage-9 TD4, TD8). Lines: the Fokker-Planck models "
            "built from the measured drift and diffusion of d = n1 - n2 (B_s(t) in both): C0 (blue, drift switches instantly) and C1 (orange, "
            "retarded boundary responses); micro (solid) = Kramers-Moyal at lag -> 0, coarse (dashed) = lag " + str(S3_dt_c()) + ". Top axis (a): the "
            "[YY] letters A-D as measured in stage 9 (D23). "
            "The wiggles of C1 at tau/N < 0.5 come from step delays that are longer than tau. " + "; ".join(parts) + " (F25, F26, F29).")


# --- TF5 ----------------------------------------------------------------------------------------------------

def fig_tf5(plt):
    fc = fc_curves()
    N = FP.N_FK
    fig = plt.figure(figsize=(7.2, 5.6), layout="constrained")
    gs = fig.add_gridspec(2, 6)
    axa, axb = fig.add_subplot(gs[0, 0:3]), fig.add_subplot(gs[0, 3:6])
    axl = [fig.add_subplot(gs[1, 0:2]), fig.add_subplot(gs[1, 2:4]), fig.add_subplot(gs[1, 4:6])]
    txt = []
    for ax, db, k in ((axa, 0.1, "a"), (axb, 0.05, "b")):
        ref = FP.kmc_spread_area(db)
        ok = np.isfinite(ref["area"]) & (ref["area"] > 0)
        ax.fill_between(ref["tN"][ok], (ref["area"] - ref["area_err"])[ok], (ref["area"] + ref["area_err"])[ok], color=C_KMC, alpha=BAND, lw=0)
        ax.plot(ref["tN"][ok], ref["area"][ok], "s", color=C_KMC, ms=2.4, ls="none")
        mt, ma = FP.mf_area(db)
        ax.plot(mt, ma, color=C_MF, lw=1.2)
        for model in ("C0", "C1"):
            for v in FP.VARIANTS:
                d = fc[(v, str(db), model)]
                ax.plot(d["tau_over_N"], d["area_over_N2"], ls=LS[v], color=MODEL_COL[model], lw=1.1)
        ax.set_xscale("log")
        ax.set_xlim(1, 50)
        ax.set_xlabel("$\\tau/N$")
        ax.set_ylabel("$A/N^2$ (one lobe)")
        ax.set_ylim(0, 0.075 if db == 0.1 else 0.03)
        letter_above(ax, k)
        if db == 0.1:
            model_legend(ax, "upper left")
        on_k = FP.onset_rules(ref["tN"], ref["area"])
        on_m = FP.onset_rules(mt, ma)
        parts = [f"dbeta = {db}: A/N^2 maximum KMC {np.nanmax(ref['area']):.4f}, MF {ma.max():.4f}; D29 onsets (threshold, linear fit): KMC "
                 f"({on_k[0]:.2f}, {on_k[1]:.2f}), MF ({on_m[0]:.2f}, {on_m[1]:.2f})"]
        for model in ("C0", "C1"):
            for v in FP.VARIANTS:
                d = fc[(v, str(db), model)]
                on = FP.onset_rules(d["tau_over_N"], d["area_over_N2"])
                parts.append(f"{model} {v} maximum {np.nanmax(d['area_over_N2']):.4f} at tau/N = {d['tau_over_N'][int(np.nanargmax(d['area_over_N2']))]:.2f}, "
                             f"onsets ({on[0]:.2f}, {on[1]:.2f})")
        txt.append("; ".join(parts))
    kl, ml, lp = FP.kmc_loops(), FP.mf_loops(), FP.read_loops()
    rms = []
    for ax, tau, k in zip(axl, (1000.0, 2000.0, 5000.0), "cde"):
        kk = kl[tau]
        ax.plot(kk["n1"][::5], kk["n2"][::5], "s", color=C_KMC, ms=2.6, ls="none")
        mm = ml[tau]
        ax.plot(np.append(mm["mf_n1_sym"], mm["mf_n1_sym"][0]), np.append(mm["mf_n2_sym"], mm["mf_n2_sym"][0]), color=C_MF, lw=1.1)
        for v in FP.VARIANTS:
            for model in ("C0", "C1"):
                m = lp[(v, model, tau)]
                ax.plot(np.append(m["n1"], m["n1"][0]), np.append(m["n2"], m["n2"][0]), ls=LS[v], color=MODEL_COL[model], lw=1.0)
                dist = np.sqrt((m["n1"] - kk["n1"]) ** 2 + (m["n2"] - kk["n2"]) ** 2)
                rms.append(f"tau = {tau:g} {model} {v} {np.sqrt(np.mean(dist ** 2)):.1f}")
        ax.plot([0, 200], [0, 200], color="0.6", lw=0.5)
        ax.set_xlim(0, 200)
        ax.set_ylim(0, 200)
        ax.set_aspect("equal")
        ax.set_xlabel("$\\langle n_1\\rangle$")
        ax.set_ylabel("$\\langle n_2\\rangle$")
        letter_above(ax, k)
    png = save(fig, os.path.join(FIGS, "TF5_area_loops_three_way_N200.png"))
    plt.close(fig)
    caption(png, "TF5. Hysteresis, three layers against KMC, N = 200, beta0 = 0.275. (a), (b) One-lobe area A/N^2 (project rules section 2: "
            "lobes split at the diagonal crossings) against tau/N, dbeta = 0.1 and 0.05: KMC (stage-9 TD8, light green, band +-1 sigma), "
            "mean field (stage-11 TM5, purple, converged period-tau orbits, IC L), C0 (blue) and C1 (orange), micro solid / coarse dashed; "
            "(c)-(e) Loops <n1>(t_i), <n2>(t_i) at tau = 1000, 2000, 5000, dbeta = 0.1: KMC "
            "(TD7, every 5th phase point), CP-symmetrised mean field (TM6), C0 and C1; grey: the diagonal. " + " | ".join(txt)
            + ". Loop rms distance to KMC (particles): " + "; ".join(rms) + " (F27, F28).")


def S3_dt_c():
    """The coarse lag, read from the product header of TF4_spread_vs_tau.csv."""
    with open(os.path.join(FP.DATA, "TF4_spread_vs_tau.csv"), encoding="utf-8") as f:
        for ln in f:
            if "dt_c = " in ln:
                return int(ln.split("dt_c = ")[1].split(" ")[0])
    return None


# --- TF6 ----------------------------------------------------------------------------------------------------

YT_FRAME = {"x": (43, 1690, 0.2, 1.8),
            "panels": {1.0: (100, 5500.0), 0.5: (360, 980.0), 0.2: (640, 680.0), 0.08: (868, 630.0)}}   # zero line (px), px per unit


def fig_tf6(plt):
    a = read_csv("TF6_thesis_model.csv")
    fig, axs = plt.subplots(2, 2, figsize=(7.0, 4.4), sharex=True, layout="constrained")
    feats, s18 = [], []
    for ax, r, k in zip(axs.ravel(), (0.08, 0.2, 0.5, 1.0), "abcd"):
        m = np.abs(a["x0_over_L"] - r) < 1e-9
        lam, C, S = a["lam"][m], a["C_eps"][m], a["S_eps"][m]
        ax.plot(lam, S, color=C_FP, lw=1.2, label="$S$")
        ax.plot(lam, C, color=C_FP, lw=1.2, ls=":", label="$C$")
        ax.axhline(0, color="0.6", lw=0.5)
        ax.set_xlim(0.2, 1.8)
        ax.set_ylabel("per unit $\\epsilon$")
        letter_above(ax, k)
        if r == 0.08:
            ax.legend(loc="upper left", ncol=2, handletextpad=0.3)
        top = ax.secondary_xaxis("top")
        top.set_xticks([])
        s18.append(S[-1])
        feats.append(f"x0/L = {r}: S minimum {S.min():.4f} at lambda = {lam[np.argmin(S)]:.2f}, C maximum {C.max():.4f} at {lam[np.argmax(C)]:.2f}, "
                     f"max |S| {np.abs(S).max():.4f}, max |C| {np.abs(C).max():.4f}")
    for ax in axs[1]:
        ax.set_xlabel("$\\lambda$")
    # points A and B of [YT] on the first panel as top-axis ticks
    top = axs[0, 0].secondary_xaxis("top")
    top.set_xticks([0.6, 1.6], ["A", "B"])
    png = save(fig, os.path.join(FIGS, "TF6_thesis_model_YT_fig41.png"))
    plt.close(fig)
    fit = read_csv("TF6b_thesis_fit.csv")
    best = fit[np.argmin(fit["score"])]
    caption(png, "TF6. Thesis model [YT] Eq. (4.4): Fokker-Planck equation of a particle in a flat well |z| < 1/2 with quadratic walls of "
            "range x0/L and a travelling force eps cos(2 pi z/lambda) sin(theta); mesh 256 + 3 x0/L on each side, Scharfetter-Gummel, Crank-Nicolson, "
            "linear response (eps = 1e-3, checked at 2 eps, F10, and by a frequency-domain solve, F12b). First Fourier components C = <z cos theta> "
            "(dotted) and S = <z sin theta> (solid) of <z>(theta) per unit eps against lambda for x0/L = 0.08, 0.2, 0.5, 1 (panels a-d); top axis (a): "
            "the points A (lambda = 0.6) and B (1.6) of [YT] Fig. 4.1. The thesis does not give Gamma, Dif, eps: Gamma = kappa Dif, Dif = dif_hat lambda/(2 pi) "
            f"with kappa = {best['kappa']:.4g}, dif_hat = {best['dif_hat']:.4g} were chosen to put the S minimum at lambda = 0.6 and the C maximum "
            f"at 0.65 for x0/L = 0.08 (scan TF6b_thesis_fit.csv, best score {best['score']:.3f}: S minimum at {best['lam_Smin']:.3f}, C maximum at "
            f"{best['lam_Cmax']:.3f}); a flat valley of nearly equal scores, so the values are not unique (F12 is a report). " + "; ".join(feats)
            + ". Differences from [YT] Fig. 4.1 (read by eye from the crop, see the overlay): S at lambda = 1.8 per unit eps is "
            + ", ".join(f"{v:.3f}" for v in s18) + " for x0/L = 0.08, 0.2, 0.5, 1, so at x0/L = 0.08 the amplitude is below the x0/L = 0.2 value (thesis: about "
            "equal); for x0/L = 1 the thesis S has its minimum near lambda = 1.65 and stays negative up to 1.8, ours has the minimum at lambda = 1.4 "
            "and rises through zero at about 1.7; for x0/L = 0.5 our S grows about twice as fast towards lambda = 1.8 as the thesis S on the common scale of "
            "the overlay (one global factor; the thesis eps is unknown and may differ per panel). Reference crop: Ref Figures/YT_fig4.1.png; "
            "overlay: Ref Figures/YT_fig4.1_check.png.")
    return png


def fig_tf6_check(plt):
    """Overlay of our curves on the [YT] Fig. 4.1 crop, registered on the frame (lambda 0.2 ... 1.8 on x; the zero line and the tick spacing of each
    panel on y), read by eye. Our y scale (arbitrary eps) is one global factor chosen so that S at lambda = 1.8, x0/L = 0.08 meets the thesis
    curve (ours x factor = 0.21 at 1.8 read from the crop)."""
    from PIL import Image
    a = read_csv("TF6_thesis_model.csv")
    im = Image.open(os.path.join(FP.REF, "YT_fig4.1.png")).convert("RGB")
    x0p, x1p, l0, l1 = YT_FRAME["x"]
    m = np.abs(a["x0_over_L"] - 0.08) < 1e-9
    thesis_S18 = (868 - 735) / 630.0
    k = thesis_S18 / a["S_eps"][m][-1]
    fig, ax = plt.subplots(figsize=(7.0, 4.0), layout="constrained")
    ax.imshow(im)
    for r, (zero, scale) in YT_FRAME["panels"].items():
        mm = np.abs(a["x0_over_L"] - r) < 1e-9
        lam = a["lam"][mm]
        px = x0p + (lam - l0) / (l1 - l0) * (x1p - x0p)
        ax.plot(px, zero - k * a["S_eps"][mm] * scale, color="#0072B2", lw=1.0)
        ax.plot(px, zero - k * a["C_eps"][mm] * scale, color="#0072B2", lw=1.0, ls=":")
    ax.set_xlim(0, im.size[0])
    ax.set_ylim(im.size[1], 0)
    ax.set_axis_off()
    png = save(fig, os.path.join(FP.REF, "YT_fig4.1_check.png"))
    plt.close(fig)
    caption(png, f"Check: our TF6 curves (blue, S solid, C dotted) over the [YT] Fig. 4.1 crop (thesis p. 70 of the PDF), registered on the frame "
            f"(lambda 0.2 ... 1.8 = pixels {x0p} ... {x1p}; zero lines and tick spacings of the four panels read by eye) with one global amplitude "
            f"factor {k:.3g} (per unit eps) chosen so that S at lambda = 1.8, x0/L = 0.08 meets the thesis curve; the thesis eps is unknown. Read by eye.")


# --- VF1 / VF2 -----------------------------------------------------------------------------------------------

def fig_vf1(plt):
    a = read_csv("VF1_solver_validation.csv", skip="#")
    sec = {}
    # two sections in one file are read by the 'kind' column
    cn = a[a["kind"] == "cn"]
    st = a[a["kind"] == "stationary"]
    fig, axs = plt.subplots(1, 2, figsize=(7.0, 2.9), layout="constrained")
    ax = axs[0]
    txt = []
    for tau, mk in ((100.0, "o"), (1000.0, "s"), (10000.0, "^")):
        m = cn["tau"] == tau
        ax.plot(cn["dt"][m], cn["max_dP"][m], mk + "-", color=C_C0, ms=3.2, lw=0.8, mfc="none" if tau != 1000 else C_C0, label=f"$\\tau$ = {tau:g}")
        dts, er = cn["dt"][m], cn["max_dP"][m]
        o = np.argsort(dts)
        order = np.polyfit(np.log(dts[o]), np.log(er[o]), 1)[0]
        txt.append(f"tau = {tau:g}: error order {order:.2f} (dt = {dts[o][0]:g} ... {dts[o][-1]:g}), error at dt = 1: "
                   f"{float(np.interp(1.0, dts[o], er[o])):.1e}")
    xs = np.array([0.1, 4.0])
    ax.plot(xs, 3e-5 * xs ** 2, color="0.5", lw=0.7, ls=":")
    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.set_xlabel("$\\Delta t$")
    ax.set_ylabel("max $|P_{CN} - P_{expm}|$")
    ax.legend(loc="lower right", handletextpad=0.3)
    letter_above(ax, "a")
    ax = axs[1]
    x = st["d"] / FP.N_FK
    ok = st["P_kmc"] > 0
    ax.fill_between(x[ok], np.maximum(st["P_kmc"][ok] - st["P_kmc_err"][ok], 1e-12), st["P_kmc"][ok] + st["P_kmc_err"][ok], color=C_KMC, alpha=BAND, lw=0)
    ax.plot(x[ok][::3], st["P_kmc"][ok][::3], "s", color=C_KMC, ms=2.4, ls="none")
    ax.plot(x, st["P_micro"], color=C_C0, lw=1.1)
    ax.plot(x, st["P_coarse"], color=C_C0, lw=1.1, ls="--")
    ax.set_yscale("log")
    ax.set_ylim(1e-8, 3e-2)
    ax.set_xlim(-1, 1)
    ax.set_xlabel("$d/N$")
    ax.set_ylabel("$P_{stat}(d)$")
    letter_above(ax, "b")
    png = save(fig, os.path.join(FIGS, "VF1_solver_validation.png"))
    plt.close(fig)
    diff = np.abs(st["P_micro"] - st["P_null"]).max()
    caption(png, "VF1. Solver validation. (a) Crank-Nicolson against the dense one-period map: max |P_CN(t_i) - P_expm(t_i)| of C0 (micro, dbeta = 0.1, "
            "B_s(t)) against the time step dt = tau/(100 k), tau = 100, 1000, 10000 (grey dotted: slope 2); " + "; ".join(txt) + " (F4, F22). (b) Stationary "
            "state of the measured chain at beta0 = 0.275: closed form P_{k+1}/P_k = w+_k/w-_{k+1} (micro solid, coarse dashed, Scharfetter-Gummel) against "
            f"the KMC P_stat(d) of FK1 (markers every 3rd d, band: seed scatter); micro closed form vs null-space solve of the generator: max difference "
            f"{diff:.1e} (F3); chi^2/dof against FK1 in F16.")


def fig_vf2(plt):
    a = read_csv("VF2_stochastic.csv")
    fig, axs = plt.subplots(1, 4, figsize=(7.4, 2.6), layout="constrained")
    taus = (300.0, 610.0, 2000.0)
    txt = []
    for ax, tau, k in zip(axs[:3], taus, "abc"):
        m = a["tau"] == tau
        t = np.arange(FP.K_PHASE) / FP.K_PHASE
        det = a[m & (a["method"] == "deterministic")]
        g = a[m & (a["method"] == "gillespie")]
        ax.fill_between(t, g["n1"] - g["n1_err"], g["n1"] + g["n1_err"], color=C_KMC, alpha=BAND, lw=0)
        ax.plot(t[::4], g["n1"][::4], "s", color=C_KMC, ms=2.4, ls="none")
        ax.plot(t, det["n1"], color=C_C0, lw=1.1)
        for meth, ls in (("langevin_0.1", "--"), ("langevin_0.05", ":")):
            l = a[m & (a["method"] == meth)]
            ax.plot(t, l["n1"], color="0.25", lw=0.9, ls=ls)
        ax.set_xlabel("$t/\\tau$")
        ax.set_ylabel("$\\langle n_1\\rangle(t)$")
        ax.set_xlim(0, 1)
        letter_above(ax, k)
        sp = {meth: (float(a[m & (a["method"] == meth)]["spread"][0]), float(a[m & (a["method"] == meth)]["spread_err"][0]))
              for meth in ("deterministic", "gillespie", "langevin_0.1", "langevin_0.05")}
        txt.append(f"tau = {tau:g}: " + ", ".join(f"{k} {v[0]:.3f}" + (f" +- {v[1]:.3f}" if v[1] > 0 else "") for k, v in sp.items()))
    ax = axs[3]
    for j, tau in enumerate(taus):
        m = a["tau"] == tau
        for i, (meth, mk) in enumerate((("deterministic", "-"), ("gillespie", "s"), ("langevin_0.1", "^"), ("langevin_0.05", "v"))):
            r = a[m & (a["method"] == meth)]
            ref = float(a[m & (a["method"] == "deterministic")]["spread"][0])
            ax.errorbar([j + 0.15 * (i - 1.5)], [(float(r["spread"][0]) - ref) / ref * 100], yerr=[float(r["spread_err"][0]) / ref * 100],
                        fmt=mk if mk != "-" else "o", color=C_C0 if meth == "deterministic" else (C_KMC if meth == "gillespie" else "0.25"),
                        ms=3.2, lw=0.6, capsize=0)
    ax.axhline(0, color="0.6", lw=0.5)
    ax.set_xticks(range(3), [f"{t:g}" for t in taus])
    ax.set_xlabel("$\\tau$")
    ax.set_ylabel("$\\bar\\Delta$ relative to C0 (%)")
    letter_above(ax, "d")
    png = save(fig, os.path.join(FIGS, "VF2_gillespie_langevin.png"))
    plt.close(fig)
    caption(png, "VF2. Stochastic checks (B.4) of C0 (micro, dbeta = 0.1, B_s(t)). (a)-(c) <n1>(t) over one period at tau = 300, 610, 2000: deterministic "
            "periodic state (blue line); exact Gillespie sampler (40000 independent walkers started from the periodic state, one period, green markers "
            "every 4th phase point, band +-1 sigma over 20 groups); Euler-Maruyama Langevin dt = 0.1 (dashed) and 0.05 (dotted), 20000 walkers. "
            "(d) Spread Delta-bar relative to the deterministic value (%), for Gillespie and the two Langevin steps (bars +-1 sigma over groups). Spread: "
            + "; ".join(txt) + " (F31, F32).")


def main(argv):
    plt = plt_setup()
    figs = [fig_tf1, fig_tf2, fig_tf3, fig_tf4, fig_tf5, fig_tf6, fig_tf6_check, fig_vf1, fig_vf2]
    for fn in figs:
        name = fn.__name__[4:].upper()
        if not argv or name in argv or name.split("_")[0] in argv:
            fn(plt)
    write_captions()
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
