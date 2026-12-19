"""fig_cround.py - stage 13 figures (CROUND_FIGURES.md): TS1-TS6, VS1, VS2.

v0.2: TS1 (shock speed), TS2 (kinematic waves), TS3-TS6 (E11, E29, E31, E17), VS1 (N = 6 validation), VS2 (locator).
Captions are written from the data into data/fig_summary_cround.txt, one line per PNG.

  python fig_cround.py            all figures of this version
  python fig_cround.py TS1 VS1    the named ones
The functions between "BEGIN COPY" and "END COPY" are verbatim copies of stage-8 code (marker = real source
file and VERSION; test K1): never edit them here. Python 3.12 of python.org (project rules section 3).
"""

import math
import os
import sys

for _v in ("OMP_NUM_THREADS", "MKL_NUM_THREADS", "OPENBLAS_NUM_THREADS"):
    os.environ.setdefault(_v, "1")

import numpy as np

import cround as C

VERSION = "0.2"
HERE = os.path.dirname(os.path.abspath(__file__))
FIGS = os.path.join(HERE, "figures")
DATA = C.DATA


# =============================================================================
# Copied verbatim from stage 8 (project rules folder rules; test K1)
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
# Colours (stage-11 code): KMC light green, exact black, mean field purple / orange, FP stage-12 blue
# =============================================================================

C_MF, C_KMC, C_CP, C_FP = mpl_color(0.15), mpl_color(0.85), "#D55E00", "#0072B2"
SUMMARY = []


def save(plt, fig, name, caption):
    os.makedirs(FIGS, exist_ok=True)
    path = os.path.join(FIGS, name)
    fig.savefig(path, dpi=300, bbox_inches="tight")
    plt.close(fig)
    SUMMARY.append(f"{name}: {caption}")
    print("wrote", path, flush=True)


# =============================================================================
# TS1: shock speed against tau (E7)
# =============================================================================

def fig_TS1(plt):
    rows = C.ts1_rows()
    # (a) one realisation, tau = 5000, Delta beta = 0.1, seed 0: x-hat(t) over two periods + phase mean
    tau, db = 5000, 0.1
    X, D = C.sc1_collect(tau, db)
    K = tau // 5
    one = X[0, 10:12].reshape(-1)                         # periods 10, 11 of seed 0
    t = 5.0 * np.arange(one.size)
    with np.errstate(all="ignore"):
        mean_ph = np.nanmean(X.reshape(-1, X.shape[2]), axis=0)
    fig, (ax, bx) = plt.subplots(1, 2, figsize=(9.2, 3.6), constrained_layout=True)
    ax.plot(t, one, ".", ms=2.5, color=C_KMC)
    ax.plot(t, np.tile(mean_ph, 2), "-", color="k", lw=1.0)
    ax.set_xlabel("t")
    ax.set_ylabel(r"$\hat x$ (sites)")
    ax.set_ylim(0, 200)
    sec = ax.secondary_xaxis("top", functions=(lambda x: x / tau, lambda x: x * tau))
    sec.set_xlabel(r"$t/\tau$")
    letter_above(ax, "a")
    styles = {0.1: ("o", "-"), 0.05: ("s", "--")}
    for db_ in (0.1, 0.05):
        rr = [r for r in rows if r["dbeta"] == db_ and np.isfinite(r["speed"])]
        tt = np.array([r["tau"] for r in rr], float)
        v = np.array([r["speed"] for r in rr])
        e = np.array([r["err"] for r in rr])
        m, ls = styles[db_]
        bx.fill_between(tt, v - e, v + e, color=C_KMC, alpha=0.3, lw=0)
        bx.plot(tt, v, marker=m, ls=ls, color=C_KMC, mfc=C_KMC, mec="k", mew=0.5, ms=5, lw=1.0,
                label=rf"configurations, $\Delta\beta={db_:g}$")
        old = [(r["tau"], r["old_D30"]) for r in rows if r["dbeta"] == db_ and np.isfinite(r["old_D30"])]
        if old:
            bx.plot(*zip(*old), marker=m, ls="none", mfc="none", mec="k", ms=6, label=r"old $n_1$ mapping (D30)")
        bx.axhline(C.MF_FRONT[db_][0], color=C_MF, lw=1.0, ls=ls, label="mean-field front" if db_ == 0.1 else None)
        if db_ in C.FP_DRIFT:
            bx.axhline(C.FP_DRIFT[db_], color=C_FP, lw=1.0, ls=":", label=r"FP $A_b/\Delta\rho$")
    bx.set_xscale("log")
    bx.set_xlabel(r"$\tau$")
    bx.set_ylabel("shock speed (sites per unit time)")
    bx.set_ylim(0, 0.36)
    sec2 = bx.secondary_xaxis("top", functions=(lambda x: x / 200, lambda x: x * 200))
    sec2.set_xlabel(r"$\tau/N$")
    letter_above(bx, "b")
    bx.legend(loc="upper center", bbox_to_anchor=(0.5, -0.22), ncol=2)
    cap = "; ".join(f"db={r['dbeta']:g} tau={r['tau']}: {r['speed']:.3f}+-{r['err']:.3f}" for r in rows)
    save(plt, fig, "TS1_shock_speed_vs_tau_N200.png", "TS1 configuration-based shock speed (H2): " + cap)


# =============================================================================
# TS2: kinematic waves (E8)
# =============================================================================

def fig_TS2(plt):
    tau, db = 5000, 0.1
    R1, R2 = [], []
    for k in range(C.N_SEEDS_SC):
        o = C.read_output(os.path.join(DATA, "sc2", f"SC2_db{C.tname(db)}_tau{tau}_s{k}.csv"))
        r1, e1, r2, e2, tj = C.phase_profile(o)
        R1.append(r1)
        R2.append(r2)
    r1, r2 = np.mean(R1, axis=0), np.mean(R2, axis=0)
    jend = len(tj) // 2 - 1
    rows = [r for r in C.wave_rows() if r["tau"] == tau and r["dbeta"] == db and r["source"] == "KMC"]
    fig, (ax, bx) = plt.subplots(1, 2, figsize=(9.2, 3.8), constrained_layout=True)
    im = ax.imshow(r1, origin="lower", aspect="auto", extent=[0.5, r1.shape[1] + 0.5, 0, tau], cmap="viridis", vmin=0, vmax=1)
    ax.set_xlabel("site $i$")
    ax.set_ylabel("$t$ (switch at 0 and $\\tau/2$)")
    fig.colorbar(im, ax=ax, label=r"$\rho_1(i,t)$", pad=0.02)
    letter_above(ax, "a")
    for sp, col in ((1, C_KMC), (2, C_CP)):
        r = r1 if sp == 1 else r2
        th, ch = C.half_change_times(r, tj, jend)
        bx.plot(np.arange(1, th.size + 1), th, ".", ms=3, color=col, label=rf"$\rho_{sp}$")
    for r in rows:
        mid = 0.5 * (r["site_lo"] + r["site_hi"])
        tm = 0.5 * (r["t_lo"] + r["t_hi"])
        v = -0.4475 if r["speed"] < 0 else 0.4069
        xs = np.array([r["site_lo"], r["site_hi"]], float)
        bx.plot(xs, tm + (xs - mid) / v, "-", color="k", lw=1.0)
    bx.set_xlabel("site $i$")
    bx.set_ylabel("half-change time after the switch")
    bx.set_xlim(0, 201)
    bx.set_ylim(0, tau / 2)
    bx.legend(loc="upper center", bbox_to_anchor=(0.5, -0.2), ncol=2)
    letter_above(bx, "b")
    cap = "; ".join(f"rho{r['species']} sites {r['site_lo']}-{r['site_hi']}: {r['speed']:+.3f}+-{r['err']:.3f} (Burgers {r['pred']:+.3f})" for r in rows)
    save(plt, fig, "TS2_kinematic_waves_N200.png", "TS2 half-change times at tau=5000, dbeta=0.1 (H4): " + cap)


# =============================================================================
# VS1: C-change validation (N = 6)
# =============================================================================

def fig_VS1(plt):
    name = "alpha_tau30"
    o = C.read_output(os.path.join(DATA, f"SC0_{name}.csv"))
    tau = float(o["header"]["tau"])
    ph = C.table(o, "phase")
    t = tau * np.arange(100) / 100
    pieces = [(15, 0.275, 0.275, 1.2, 0.8), (15, 0.275, 0.275, 0.8, 1.2)]
    fq = C.floquet_alpha(6, pieces, t)
    e1, e2 = C.mean_numbers(fq["P_t"], 6)
    fig, axs = plt.subplots(1, 3, figsize=(11.5, 3.6), constrained_layout=True)
    ax = axs[0]
    for col, k, ex in ((C_KMC, 2, e1), (C_CP, 4, e2)):
        ax.fill_between(t, ph[:, k] - ph[:, k + 1], ph[:, k] + ph[:, k + 1], color=col, alpha=0.35, lw=0)
        ax.plot(t, ph[:, k], ".", ms=3, color=col)
        ax.plot(t, ex, "-", color="k", lw=1.0)
    ax.set_xlabel("$t$")
    ax.set_ylabel(r"$\langle n_1\rangle,\ \langle n_2\rangle$")
    letter_above(ax, "a")
    ax = axs[1]
    r1, er1, r2, er2, tj = C.phase_profile(o)
    x1, x2 = C.site_profiles(fq["P_t"], 6)
    sites = np.arange(1, 7)
    for j, ls in ((25, "-"), (75, "--")):
        for r, er, x, col in ((r1, er1, x1, C_KMC), (r2, er2, x2, C_CP)):
            ax.fill_between(sites, r[j] - er[j], r[j] + er[j], color=col, alpha=0.35, lw=0)
            ax.plot(sites, r[j], "o", ms=3, color=col)
            ax.plot(sites, x[j], ls, color="k", lw=1.0)
    ax.set_xlabel("site $i$")
    ax.set_ylabel(r"$\rho_1(i),\ \rho_2(i)$")
    letter_above(ax, "b")
    ax = axs[2]
    files = [os.path.join(DATA, f"SC0_static_s{k}.csv") for k in range(10)]
    ex = C.exact2()
    ref = C.static_flux_expectation(6, ex.article_rates(0.275, 0.275))
    runs = [C.read_output(f) for f in files]
    T = float(runs[0]["header"]["T"])
    for ev, mk, col in (("in1", "o", C_KMC), ("out1", "s", C_MF), ("in2", "^", C_CP), ("out2", "v", C_FP)):
        k = {"in1": 1, "out1": 2, "in2": 3, "out2": 4}[ev]
        xe, ym, ye = [], [], []
        for n1 in range(7):
            for n2 in range(7 - n1):
                if ref[ev][n1, n2] <= 0:
                    continue
                v = [C.flux(r).get((n1, n2), (0, 0, 0, 0, 0))[k] / T for r in runs]
                xe.append(ref[ev][n1, n2])
                ym.append(np.mean(v))
                ye.append(np.std(v, ddof=1) / np.sqrt(len(v)))
        ax.errorbar(xe, ym, ye, fmt=mk, ms=3, color=col, lw=0.8, elinewidth=0.6, label=ev)
    lim = [1e-5, 0.3]
    ax.plot(lim, lim, "-", color="k", lw=0.8)
    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.set_xlim(lim)
    ax.set_ylim(lim)
    ax.set_xlabel("exact rate $\\times P$")
    ax.set_ylabel("KMC count / $T$")
    ax.legend(loc="upper center", bbox_to_anchor=(0.5, -0.2), ncol=4)
    letter_above(ax, "c")
    save(plt, fig, "VS1_cround_validation_N6.png", "VS1 N = 6 validation of tasep2 v1.2: alpha drive tau=30 (a), phase profiles at t=7.5, 22.5 (b), static flux per state and event, 10 seeds (c); statistics in test_cround G9-G12")



# =============================================================================
# TS3: entry drive against exit drive (E11)
# =============================================================================

def top_ticks(ax, pos, labels):
    sec = ax.secondary_xaxis("top")
    sec.set_xticks(list(pos))
    sec.set_xticklabels(labels)
    return sec


def fig_TS3(plt):
    cal = C.calibrate_dalpha()
    fig, (ax, bx) = plt.subplots(1, 2, figsize=(9.6, 3.8), constrained_layout=True)
    cap = []
    for db, ls in ((0.1, "-"), (0.05, "--")):
        b = [r for r in C.beta_rows(db) if r["tau"] >= 20]
        xb = np.array([r["tau"] / 200 for r in b])
        yb, eb = np.array([r["spread"] for r in b]) / 200, np.array([r["err"] for r in b]) / 200
        ax.fill_between(xb, yb - eb, yb + eb, color=C_KMC, alpha=0.3, lw=0)
        ax.plot(xb, yb, ls, color=C_KMC, lw=1.0, label=rf"exit drive $\Delta\beta={db:g}$")
        ab = np.array([r["A_over_N2"] for r in b])
        eab = np.array([r["A_over_N2_err"] for r in b])
        bx.fill_between(xb, ab - eab, ab + eab, color=C_KMC, alpha=0.3, lw=0)
        bx.plot(xb, ab, ls, color=C_KMC, lw=1.0)
        rows = C.sc3_table(db)
        xa = np.array([r["tau_over_N"] for r in rows])
        ya, ea = np.array([r["spread"] for r in rows]) / 200, np.array([r["err"] for r in rows]) / 200
        ax.fill_between(xa, ya - ea, ya + ea, color=C_CP, alpha=0.3, lw=0)
        ax.plot(xa, ya, ls, color=C_CP, lw=1.0, label=rf"entry drive $\Delta\alpha={C.DALPHA[db]:.3g}$")
        aa = np.array([r["A"] for r in rows]) / 200 ** 2
        eaa = np.array([r["A_err"] for r in rows]) / 200 ** 2
        bx.fill_between(xa, aa - eaa, aa + eaa, color=C_CP, alpha=0.3, lw=0)
        bx.plot(xa, aa, ls, color=C_CP, lw=1.0)
        cap.append(f"dbeta {db:g}: dalpha {C.DALPHA[db]:.5f}, alpha-drive spread/N {ya.min():.3f}..{ya.max():.3f} (beta {yb.min():.3f}..{yb.max():.3f}), max A/N^2 alpha {np.nanmax(aa):.4f} (beta {np.nanmax(ab):.4f})")
    for a in (ax, bx):
        a.set_xscale("log")
        a.set_xlabel(r"$\tau/N$")
    ax.set_ylabel(r"$\bar\Delta/N$")
    bx.set_ylabel(r"one-lobe $A/N^2$")
    top_ticks(ax, [140 / 200, 190 / 200, 300 / 200, 610 / 200], ["A", "B", "C", "D"])
    b1 = [r for r in C.beta_rows(0.1) if r["tau"] >= 20]
    i1, ro = C.onsets([r["tau"] / 200 for r in b1], [r["A_over_N2"] for r in b1])
    ra = C.sc3_table(0.1)
    ia, roa = C.onsets([r["tau_over_N"] for r in ra], [r["A"] / 200 ** 2 for r in ra])
    top_ticks(bx, [ro[0], ia], [r"$\beta$", r"$\alpha$"])
    letter_above(ax, "a")
    letter_above(bx, "b")
    ax.legend(loc="upper center", bbox_to_anchor=(0.5, -0.2), ncol=2)
    save(plt, fig, "TS3_entry_vs_exit_drive_N200.png", "TS3 entry (alpha) against exit (beta) drive, N = 200, top ticks: [YY] letters A-D of the beta drive (a), beta line-fit onset " + f"{ro[0]:.2f} and alpha first A/N^2 > 0.01 at {ia:.2f} (b); " + "; ".join(cap))


# =============================================================================
# TS4: bridge with traffic lights (E29)
# =============================================================================

def fig_TS4(plt):
    rows = C.sc4_table()
    fig, (ax, bx) = plt.subplots(1, 2, figsize=(9.6, 3.8), constrained_layout=True)
    sty = {(1.0, 0.0): (C_KMC, "-"), (1.0, 0.1): (C_KMC, "--"), (0.1, 0.0): (C_CP, "-"), (0.1, 0.1): (C_CP, "--")}
    opt = []
    cap = []
    for (delta, r), (col, ls) in sty.items():
        rr = [x for x in rows if x["delta"] == delta and x["r"] == r]
        x = np.array([q["tau_over_N"] for q in rr])
        J, JE = np.array([q["J"] for q in rr]), np.array([q["J_err"] for q in rr])
        jm, jE = np.array([q["jam1"] for q in rr]), np.array([q["jam1_err"] for q in rr])
        ax.fill_between(x, J - JE, J + JE, color=col, alpha=0.3, lw=0)
        ax.plot(x, J, ls, color=col, lw=1.0, label=rf"$\delta={delta:g}$, $r={r:g}$")
        bx.fill_between(x, jm - jE, jm + jE, color=col, alpha=0.3, lw=0)
        bx.plot(x, jm, ls, color=col, lw=1.0)
        o = C.optimum(x, J, JE, "max")
        opt.append(o[0])
        cap.append(f"delta {delta:g} r {r:g}: J {J.min():.4f}..{J.max():.4f}, optimum tau/N {o[0]:.3g}{' (grid edge)' if o[4] else ''}; jam {jm.min():.3f}..{jm.max():.3f}")
    for a in (ax, bx):
        a.set_xscale("log")
        a.set_xlabel(r"$\tau/N$")
    ax.set_ylabel(r"throughput $J=(J_1+J_2)/2$")
    bx.set_ylabel("jam fraction")
    top_ticks(ax, sorted(set(round(o, 6) for o in opt)), ["opt"] * len(set(round(o, 6) for o in opt)))
    letter_above(ax, "a")
    letter_above(bx, "b")
    ax.legend(loc="upper center", bbox_to_anchor=(0.5, -0.2), ncol=2)
    save(plt, fig, "TS4_bridge_traffic_lights_N100.png", "TS4 bridge with traffic lights, N = 100, beta = 1 (H6): " + "; ".join(cap))


# =============================================================================
# TS5: pulsed initiation (E31)
# =============================================================================

def fig_TS5(plt):
    rows = C.sc5_table()
    sel = [rows[i] for i in (5, 8, 11)]                      # three tau/N
    fig, (ax, bx) = plt.subplots(1, 2, figsize=(9.6, 3.8), constrained_layout=True)
    for r, col in zip(sel, (C_MF, C_KMC, C_CP)):
        ph = np.arange(100) / 100
        m = r["profile"] / r["profile"].mean()
        e = r["profile_err"] / r["profile"].mean()
        ax.fill_between(ph, m - e, m + e, color=col, alpha=0.3, lw=0)
        ax.plot(ph, m, "-", color=col, lw=1.0, label=rf"$\tau/N={r['tau_over_N']:.2g}$")
    ax.set_xlabel(r"$t/\tau$")
    ax.set_ylabel(r"$J_{\rm out}(t)/\langle J\rangle$")
    ax.legend(loc="upper center", bbox_to_anchor=(0.5, -0.2), ncol=3)
    letter_above(ax, "a")
    x = np.array([r["tau_over_N"] for r in rows])
    g, ge = np.array([r["gain"] for r in rows]), np.array([r["gain_err"] for r in rows])
    bx.fill_between(x, g - ge, g + ge, color=C_KMC, alpha=0.3, lw=0)
    bx.plot(x, g, "o-", color=C_KMC, lw=1.0, ms=3, mec="k", mew=0.4)
    bx.set_xscale("log")
    bx.set_xlabel(r"$\tau/N$")
    bx.set_ylabel("gain (amplitude / quasi-static)")
    cx = bx.twinx()
    big = np.array([r["amp"] / r["amp_err"] > 5 for r in rows])
    ph_, pe = np.array([r["phase"] for r in rows]), np.array([r["phase_err"] for r in rows])
    cx.errorbar(x[big], ph_[big], pe[big], fmt="s", color=C_CP, ms=3, mec="k", mew=0.4, lw=0.8)
    cx.set_ylabel("phase lag (rad, mod $2\\pi$)")
    top_ticks(bx, [1 / 0.6], ["transit"])
    letter_above(bx, "b")
    save(plt, fig, "TS5_translation_pulsed_initiation_N200.png", "TS5 one species, alpha = 0.2 (1 + 0.5 s(t)), N = 200 (H7): " + "; ".join(f"tau/N {r['tau_over_N']:.3g}: gain {r['gain']:.3f}+-{r['gain_err']:.3f}, phase {r['phase']:.2f}+-{r['phase_err']:.2f} rad" for r in rows if r["amp"] / r["amp_err"] > 5))


# =============================================================================
# TS6: probability-flux loops (E17)
# =============================================================================

def fig_TS6(plt):
    N = 200
    s = C.flux_summary("b0.275_N200", N)
    om, p = s["om_mean"], s["p_mean"]
    outs = C.flux_runs("b0.275_N200")
    Ks = [C.flux_fields(C.flux(o), N, float(o["header"]["T"])) for o in outs]
    K1 = np.mean([k[0] for k in Ks], axis=0)
    K2 = np.mean([k[1] for k in Ks], axis=0)
    fig, (ax, bx) = plt.subplots(1, 2, figsize=(9.6, 4.0), constrained_layout=True)
    from matplotlib.colors import LogNorm
    pm = np.ma.masked_less_equal(p[:N + 1, :N + 1].T, 0)
    ax.imshow(pm, origin="lower", cmap="Greys", norm=LogNorm(vmin=max(pm.min(), 1e-9), vmax=pm.max()), extent=[-0.5, N + 0.5, -0.5, N + 0.5])
    g = 10
    xs = np.arange(g // 2, N + 1 - g // 2, g)
    X, Y = np.meshgrid(xs, xs, indexing="ij")
    U = np.array([[K1[i - g // 2:i + g // 2, j - g // 2:j + g // 2].mean() for j in xs] for i in xs])
    V = np.array([[K2[i - g // 2:i + g // 2, j - g // 2:j + g // 2].mean() for j in xs] for i in xs])
    ok = (X + Y <= N - g // 2) & (np.hypot(U, V) > 0)
    ax.quiver(X[ok], Y[ok], U[ok], V[ok], color=C_CP, angles="xy", scale_units="xy", scale=np.hypot(U, V)[ok].max() / (1.5 * g), width=0.004)
    ax.set_xlabel("$n_1$")
    ax.set_ylabel("$n_2$")
    letter_above(ax, "a")
    n = np.arange(N + 2)
    d = n[:, None] - n[None, :]
    cap = []
    for tag, col, ls in (("b0.265_N200", C_MF, "-"), ("b0.275_N200", C_KMC, "-"), ("b0.285_N200", C_CP, "-")):
        ss = C.flux_summary(tag, N)
        prof = np.array([[o[d == dd].sum() for dd in range(-N, N + 1)] for o in [ss["om_mean"]]])[0]
        sd = np.array([[(C.flux_fields(C.flux(o), N, float(o["header"]["T"]))[3])[d == dd].sum() for dd in range(-N, N + 1)] for o in C.flux_runs(tag)])
        w = 8
        kern = np.ones(w) / w
        m = np.convolve(sd.mean(0), kern, mode="same")
        e = np.convolve(sd.std(0, ddof=1) / math.sqrt(len(sd)), kern, mode="same")
        dd = np.arange(-N, N + 1)
        bx.fill_between(dd, m - e, m + e, color=col, alpha=0.3, lw=0)
        bx.plot(dd, m, ls, color=col, lw=1.0, label=rf"$\beta={tag.split('_')[0][1:]}$")
        cap.append(f"{tag}: leg1 {ss['leg1'].mean():.2e}, leg2 {ss['leg2'].mean():.2e}")
    bx.set_xlabel(r"$d=n_1-n_2$")
    bx.set_ylabel(r"curl $\omega$ summed on $n_1-n_2=d$")
    bx.legend(loc="upper center", bbox_to_anchor=(0.5, -0.2), ncol=3)
    letter_above(bx, "b")
    save(plt, fig, "TS6_flux_loops_N200.png", "TS6 probability-flux loops, N = 200 (H8): (a) p(n1, n2) at beta = 0.275 with the net current field coarse-grained over 10 x 10 states; (b) plaquette curl summed on the lines n1 - n2 = d, 8-point running mean, band = sem over 8 seeds; " + "; ".join(cap))


# =============================================================================
# VS2: locator check
# =============================================================================

def fig_VS2(plt):
    from matplotlib.colors import LogNorm
    xs, xm, n, nsn = C.locator_check()
    fig, ax = plt.subplots(figsize=(4.8, 4.2), constrained_layout=True)
    h = ax.hist2d(xm, xs, bins=40, range=[[0, 200], [0, 200]], cmap="Greys", norm=LogNorm())
    ax.plot([0, 200], [0, 200], "-", color=C_CP, lw=1.0)
    ax.set_xlabel(r"$x(n_1)$ ([FP] C.4)")
    ax.set_ylabel(r"$\hat x$ (configuration)")
    fig.colorbar(h[3], ax=ax, label="snapshots", pad=0.02)
    d = xs - xm
    save(plt, fig, "VS2_shock_locator_check_N200.png", f"VS2 locator check (H1): {n} accepted of {nsn} static snapshots (N = 200, beta = 0.275); mean(x-hat - x(n1)) = {d.mean():+.1f} sites, scatter {d.std():.1f} sites, correlation {np.corrcoef(xs, xm)[0, 1]:.2f}")

# =============================================================================

FIGURES = {"TS1": fig_TS1, "TS2": fig_TS2, "TS3": fig_TS3, "TS4": fig_TS4, "TS5": fig_TS5, "TS6": fig_TS6, "VS1": fig_VS1, "VS2": fig_VS2}


def main(argv):
    names = [a for a in argv if not a.startswith("--")] or list(FIGURES)
    plt = plt_setup()
    for n in names:
        FIGURES[n](plt)
    path = os.path.join(DATA, "fig_summary_cround.txt")
    old = {}
    if os.path.exists(path):
        for line in open(path, encoding="utf-8"):
            if ": " in line:
                old[line.split(": ", 1)[0]] = line.rstrip("\n")
    for s in SUMMARY:
        old[s.split(": ", 1)[0]] = s
    with open(path, "w", encoding="utf-8", newline="\n") as f:
        f.write("\n".join(old[k] for k in sorted(old)) + "\n")
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
