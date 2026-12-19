"""fig_protB.py - stage 16 figures FC1-FC8 and the animation (DRIVEPROT_B_FIGURES.md); captions written from the data to
data/fig_summary_protB.txt. Run: py -3.12 fig_protB.py [--anim]
--report: only FC2 at print size -> figures/report/binder.png."""
import os
for _v in ("OMP_NUM_THREADS", "MKL_NUM_THREADS", "OPENBLAS_NUM_THREADS"):
    os.environ.setdefault(_v, "1")
import csv
import shutil
import sys
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import protB as P

OUT = os.path.join(P.HERE, "figures")
COLL = os.path.join(P.HERE, "..", "..", "figures", "16) Two Species - Drive Protocols B")
os.makedirs(OUT, exist_ok=True)
os.makedirs(COLL, exist_ok=True)
CAP = []
CMAP = "RdBu_r"
# Report copy (--report): drawn 1:1 at its print width [inches]; reads saved data only, writes only figures/report/<name>.png.
REPORT_RC = {"font.size": 7, "axes.labelsize": 7, "axes.titlesize": 7, "xtick.labelsize": 6.5, "ytick.labelsize": 6.5,
             "legend.fontsize": 6.5, "axes.linewidth": 0.6, "xtick.major.width": 0.6, "ytick.major.width": 0.6,
             "xtick.minor.width": 0.4, "ytick.minor.width": 0.4, "axes.labelpad": 2, "legend.handlelength": 1.6}


def rows(name):
    return [r for r in csv.DictReader(l for l in open(os.path.join(P.DATA, name)) if not l.startswith("#"))]


def col(rr, k):
    return np.array([float(r[k]) for r in rr])


def save(fig, name, caption):
    p = os.path.join(OUT, name)
    fig.savefig(p, dpi=300)
    plt.close(fig)
    shutil.copyfile(p, os.path.join(COLL, name))
    CAP.append(f"{name}: {caption}")


def band(ax, x, y, e, c, label, ls="-", marker="o", lw=1.1):
    ax.fill_between(x, y - e, y + e, color=c, alpha=0.22, lw=0)
    ax.plot(x, y, ls=ls, marker=marker, ms=3.5, lw=lw, color=c, label=label)


def cross(x, y, lev):
    for i in range(len(x) - 1):
        if (y[i] - lev) * (y[i + 1] - lev) <= 0 and y[i] != y[i + 1]:
            return x[i] + (lev - y[i]) * (x[i + 1] - x[i]) / (y[i + 1] - y[i])
    return np.nan


q1 = rows("Q1_summary.csv")
q2 = rows("Q2_summary.csv")
dr = rows("WB_dr_reanalysis.csv")
mf15 = [r for r in csv.DictReader(l for l in open(os.path.join(P.STAGE15, "MF_prediction_table.csv")) if not l.startswith("#"))
        if r["ic"] == "L" and r["beta0"] == "0.275"]
DBC = {"0.05": "C0", "0.1": "C3"}
NC = {"50": "C0", "100": "C1", "200": "C2", "300": "C4", "400": "C3"}


def fc2(report=False):
    """FC2: Binder cumulant and chi vs tau/N, N = 50..400 (saved summaries only)."""
    fig, axs = plt.subplots(1, 2, figsize=(3.46, 2.6) if report else (9.2, 3.6))
    lw = {"lw": 0.9} if report else {}
    for Nn in ("50", "100", "200", "300", "400"):
        rr = sorted([r for r in dr if r["N"] == Nn], key=lambda r: float(r["tau_over_N"]))
        x = col(rr, "tau_over_N")
        band(axs[0], x, col(rr, "U"), col(rr, "U_err"), NC[Nn], rf"$N={Nn}$", marker="", **lw)
        band(axs[1], x, col(rr, "chi"), col(rr, "chi_err"), NC[Nn], rf"$N={Nn}$", marker="", **lw)
    rr = [r for r in q1 if r["dbeta"] == "0.1" and float(r["tau_over_N"]) <= 12]
    axs[0].plot(col(rr, "tau_over_N"), col(rr, "U"), "kx", ms=4, label=r"$N=100$ exact $Q$ (Q1)")
    axs[1].plot(col(rr, "tau_over_N"), col(rr, "chi"), "kx", ms=4, label=r"$N=100$ exact $Q$ (Q1)")
    axs[0].axhline(2 / 3, color="gray", lw=0.7, ls=":")
    axs[0].axhline(0, color="gray", lw=0.7, ls=":")
    axs[0].set_ylabel(r"Binder cumulant $U_{\rm dyn}=1-\langle Q^4\rangle/3\langle Q^2\rangle^2$")
    axs[1].set_ylabel(r"$\chi_{\rm dyn}=N(\langle Q^2\rangle-\langle|Q|\rangle^2)$")
    for ax in axs:
        ax.set_xlabel(r"drive period $\tau/N$")
        if not report:
            ax.legend(fontsize=6.5, frameon=False, ncol=2)
    if report:
        for ax in axs:
            for ln in ax.lines:
                if ln.get_marker() == "x":
                    ln.set_markersize(2.5); ln.set_markeredgewidth(0.6)
        fig.legend(*axs[0].get_legend_handles_labels(), loc="lower center", ncol=3, frameon=False, columnspacing=1.2, labelspacing=0.3)
        fig.tight_layout(rect=(0, 0.13, 1, 1), pad=0.3)
    else:
        fig.tight_layout()
    return fig


if "--report" in sys.argv:
    REPORT_DIR = os.path.join(P.HERE, "..", "..", "figures", "report")
    os.makedirs(REPORT_DIR, exist_ok=True)
    with plt.rc_context(REPORT_RC):
        fc2(report=True).savefig(os.path.join(REPORT_DIR, "binder.png"), dpi=300)
    sys.exit()

# ---------------------------------------------------------------- FC1: <|Q|> vs tau/N and P(Q)
fig, axs = plt.subplots(1, 2, figsize=(9.2, 3.7))
ax = axs[0]
txt = []
for db in ("0.05", "0.1"):
    rr = [r for r in q1 if r["dbeta"] == db]
    x = col(rr, "tau_over_N")
    band(ax, x, col(rr, "absQ"), col(rr, "absQ_err"), DBC[db], rf"KMC $N=100$, $\Delta\beta={db}$")
    mm = [r for r in mf15 if abs(float(r["dbeta"]) - float(db)) < 1e-9]
    ax.plot(col(mm, "tau_over_N"), np.abs(col(mm, "Q_over_N")), ls="--", lw=1, color=DBC[db], label=rf"mean field, $\Delta\beta={db}$")
    a = col(rr, "absQ")
    txt.append(f"Delta beta = {db}: <|Q_dyn|> = {a[x <= 1].mean():.3f} for tau/N <= 1, {a[-1]:.3f} at tau/N = {x[-1]:g}")
ax.axvline(6.64, color="C3", lw=0.8, ls=":", label=r"hysteresis onset $N=200$ ($\Delta\beta=0.1$)")
ax.axvline(7.41, color="C0", lw=0.8, ls=":", label=r"hysteresis onset $N=200$ ($\Delta\beta=0.05$)")
ax.set_xscale("log")
ax.set_xlabel(r"drive period $\tau/N$")
ax.set_ylabel(r"$\langle|Q_{\rm dyn}|\rangle$ (period mean of $m=(n_1-n_2)/N$)")
ax.set_ylim(0, 0.65)
ax.legend(fontsize=6.5, frameon=False, loc="upper right")
ax = axs[1]
for tau, c in ((90, "C0"), (700, "C1"), (2240, "C3")):
    qs = [P.per_period(P.read(os.path.join(P.DATA, "q1", f"Q1_N100_db0.1_tau{tau}_s{k}.csv")), 100)["Q"] for k in range(3)]
    q = np.concatenate(qs)
    q = np.concatenate([q, -q])                                      # CP-symmetrised
    h, e = np.histogram(q, bins=np.linspace(-0.8, 0.8, 81), density=True)
    ax.step(0.5 * (e[1:] + e[:-1]), h, where="mid", color=c, lw=1.1, label=rf"$\tau/N={tau / 100:g}$")
ax.set_xlabel(r"$Q_{\rm dyn}$ per period")
ax.set_ylabel(r"probability density $P(Q_{\rm dyn})$")
ax.legend(fontsize=7, frameon=False, title=r"$N=100$, $\Delta\beta=0.1$", title_fontsize=7)
fig.tight_layout()
save(fig, "FC1_Qdyn_vs_tau.png",
     "Dynamic order parameter Q_dyn = (1/tau) int_period m dt, N = 100, beta0 = 0.275, 3 seeds, >= 2000 periods each. (a) <|Q_dyn|> "
     "against tau/N (bands: jackknife over seed x block groups), mean-field Q/N dashed (stage-15 table, IC L), dotted lines: stage-9 "
     "hysteresis onsets (N = 200). " + "; ".join(txt) + ". (b) CP-symmetrised P(Q_dyn), Delta beta = 0.1, tau/N = 0.9, 7, 22.4.")

# ---------------------------------------------------------------- FC2: Binder and chi vs tau/N, N = 50..400
fig = fc2()
umin = {Nn: min(float(r["U"]) for r in dr if r["N"] == Nn) for Nn in NC}
save(fig, "FC2_binder_chi_finite_size.png",
     "Finite size of Q_dyn, Delta beta = 0.1, beta0 = 0.275: Binder cumulant U_dyn (a) and chi_dyn (b) against tau/N for N = 50, 100, "
     "200, 300, 400 (stage-9 DR3/DR1 runs re-analysed: Riemann period means from 10 samples per period, unbiased by test W5; 2-4 seeds; "
     "bands jackknife), crosses: N = 100 with exact per-period Q (Q1). Dotted lines U = 2/3 and 0. Minimum U per N: "
     + ", ".join(f"{k}: {v:.2f}" for k, v in umin.items()) + ". U is non-monotone and negative for N >= 200: no common crossing.")

# ---------------------------------------------------------------- FC3: switching probability
fig, axs = plt.subplots(1, 2, figsize=(9.2, 3.7), sharey=True)
fp = rows("Q1_first_passage.csv")
half = {}
for Nn in ("50", "100", "200", "300", "400"):
    rr = sorted([r for r in dr if r["N"] == Nn], key=lambda r: float(r["tau_over_N"]))
    x = col(rr, "tau_over_N")
    band(axs[0], x, col(rr, "Psw_m0.25"), col(rr, "Psw_m0.25_err"), NC[Nn], rf"$N={Nn}$ (stage 9)", marker="")
    half[("0.1", Nn)] = cross(x, col(rr, "Psw_m0.25"), 0.5)
for db, ax in (("0.1", axs[0]), ("0.05", axs[1])):
    rr = [r for r in q1 if r["dbeta"] == db]
    x = col(rr, "tau_over_N")
    ax.plot(x, col(rr, "Psw_m0.25"), "ko", ms=3.5, label=r"$N=100$ (Q1)")
    half[(db, "100Q1")] = cross(x, col(rr, "Psw_m0.25"), 0.5)
    ts = np.array([float(r["t_switch"]) for r in fp if r["dbeta"] == db and r["tau"] == "3000"])
    xx = np.geomspace(0.5, 30, 200)
    ax.plot(xx, [np.mean(ts <= 50 * v) for v in xx], "k--", lw=1, label=r"$F(\tau/2)$, $N=100$ (from $\tau/N=30$)")
for Nn in ("50", "200"):
    rr = [r for r in q2 if r["N"] == Nn]
    x = col(rr, "tau_over_N")
    band(axs[1], x, col(rr, "Psw_m0.25"), col(rr, "Psw_m0.25_err"), NC[Nn], rf"$N={Nn}$ (Q2)")
    half[("0.05", Nn)] = cross(x, col(rr, "Psw_m0.25"), 0.5)
axs[0].axvspan(4, 6, color="gray", alpha=0.12, lw=0, label="predicted (spec A.2)")
axs[1].axvspan(7, 11, color="gray", alpha=0.12, lw=0, label="predicted (spec A.2)")
for ax, db in zip(axs, ("0.1", "0.05")):
    ax.set_xscale("log")
    ax.set_xlabel(r"drive period $\tau/N$")
    ax.set_title(rf"$\Delta\beta={db}$", fontsize=9)
    ax.legend(fontsize=6.5, frameon=False, loc="upper left")
axs[0].set_ylabel(r"$P_{\rm sw}$ = P(switch in a half-period | start disfavoured)")
fig.tight_layout()
save(fig, "FC3_switching_probability.png",
     "Switching probability per half-period (two-threshold telegraph, m* = 0.25; beta0 = 0.275), against tau/N. Left Delta beta = 0.1: "
     "N = 50-400 from the stage-9 runs (bands: binomial / seed error), N = 100 Q1 (points); right Delta beta = 0.05: N = 50, 200 (Q2) "
     "and 100 (Q1). Dashed: memoryless prediction F(tau/2) from the first-passage times at tau/N = 30. Grey: predicted range. "
     "P_sw = 1/2 at tau/N: " + ", ".join(f"dbeta {k[0]} N {k[1]}: {v:.1f}" for k, v in half.items()) + ".")

# ---------------------------------------------------------------- FC4: kymographs
fig, axs = plt.subplots(2, 3, figsize=(9.6, 6.2), sharex=True)
kc = []
for row, tau in enumerate((2000, 5000)):
    T, arr, j, m = P.sc1_period(tau, 0.1)
    cfg = arr[j].astype(int)
    single = np.where(cfg == 1, 1.0, np.where(cfg == 2, -1.0, 0.0))
    x_s, _ = P.lab_shock(arr[j])
    tt = (T[j] - T[j][0]) / tau
    A, tj, _ = P.sc2_average(tau, 0.1)
    Mk, tm, s1, s2 = P.mf_kymo(tau, 0.1)
    for c, (img, ts, title) in enumerate(((single, tt, "KMC, one period"), (A, tj / tau, "KMC, period average"),
                                          (Mk, tm / tau, "mean field"))):
        ax = axs[row, c]
        im = ax.imshow(img, aspect="auto", origin="lower", cmap=CMAP, vmin=-1, vmax=1, interpolation="nearest",
                       extent=(0.5, 200.5, ts[0], ts[-1] + (ts[1] - ts[0])))
        if c == 0:
            ax.plot(x_s, tt, ".", ms=0.6, color="k")
        if c == 2:
            ax.plot(s1, ts, "-", lw=0.8, color="k")
            ax.plot(s2, ts, "-", lw=0.8, color="k")
        ax.set_title(rf"{title}, $\tau={tau}$", fontsize=8)
        if row == 1:
            ax.set_xlabel("site $i$")
        if c == 0:
            ax.set_ylabel(r"phase $t/\tau$")
    kc.append(f"tau = {tau}: period {j} of 500 (seed 0, A.6 rule)")
fig.colorbar(im, ax=axs, shrink=0.6, label=r"$\rho_1-\rho_2$ (one period: species on the site)")
save(fig, "FC4_kymograph_kmc_vs_mf.png",
     "Kymographs of rho1 - rho2 over one period, N = 200, Delta beta = 0.1, beta0 = 0.275 (stage-13 data): left one KMC period "
     "(snapshots every 5 time units; dots: fitted shock position), middle KMC period average (SC2, 4 seeds, 200 phase bins), right "
     "lattice mean-field periodic orbit (lines: steepest-gradient shock of rho1, rho2). " + "; ".join(kc) + ".")

# ---------------------------------------------------------------- FC5: ratchet
if os.path.exists(os.path.join(P.DATA, "RT1_summary.csv")):
    rt = rows("RT1_summary.csv")
    mfp = rows("WB_predictions.csv")
    fig, axs = plt.subplots(1, 2, figsize=(9.2, 3.6))
    for tag, c, sg, lab in (("p0.25s+", "C3", 1, r"$p=0.25$"), ("p0.25s-", "C0", -1, r"$p=0.25$ mirror ($\times-1$)")):
        rr = [r for r in rt if r["tag"] == tag]
        x = col(rr, "tau_over_N")
        band(axs[0], x, sg * col(rr, "R"), col(rr, "R_err"), c, lab)
        band(axs[1], x, sg * col(rr, "dJ"), col(rr, "dJ_err"), c, lab)
    rr = [r for r in rt if r["tag"] == "p0.5s+"]
    axs[0].plot(col(rr, "tau_over_N"), col(rr, "R"), "ks", ms=4, label=r"$p=0.5$ control")
    axs[1].plot(col(rr, "tau_over_N"), col(rr, "dJ"), "ks", ms=4, label=r"$p=0.5$ control")
    for ic, ls in (("L", "--"), ("R", ":")):
        mm = [r for r in mfp if r["kind"] == "ratchet+" and r["ic"] == ic]
        axs[0].plot(col(mm, "tau_over_N"), col(mm, "Q_over_N"), ls=ls, color="gray", lw=1, label=f"mean field, IC {ic}")
    for ax in axs:
        ax.set_xscale("log")
        ax.axhline(0, color="gray", lw=0.6)
        ax.set_xlabel(r"drive period $\tau/N$")
        ax.legend(fontsize=6.5, frameon=False)
    axs[0].set_ylabel(r"rectification $R=\langle Q_{\rm dyn}\rangle$")
    axs[1].set_ylabel(r"$\langle J_1-J_2\rangle$ (exit current difference)")
    fig.tight_layout()
    xr = col([r for r in rt if r["tag"] == "p0.25s+"], "tau_over_N")
    yr = col([r for r in rt if r["tag"] == "p0.25s+"], "R")
    save(fig, "FC5_ratchet.png",
         "Ratchet drive (zero-mean duty cycle p = 0.25: beta1 = beta0 - 0.1 for tau/4, beta0 + 0.033 for 3 tau/4; beta2 mirrored), "
         "N = 100, 3 seeds: rectification R = <Q_dyn> (a) and <J1 - J2> (b) against tau/N; mirror drive plotted as -R; squares: "
         "symmetric p = 0.5 control; grey: mean field from the two initial legs (bistable below tau/N ~ 17). KMC R ranges "
         f"{yr.min():.3f} to {yr.max():.3f}; sign change at tau/N = {cross(xr, yr, 0):.1f}.")

# ---------------------------------------------------------------- FC6: in-phase
if os.path.exists(os.path.join(P.DATA, "IP1_summary.csv")):
    ip = rows("IP1_summary.csv")
    fig, axs = plt.subplots(1, 2, figsize=(9.2, 3.6))
    for db in ("0.05", "0.1"):
        rr = [r for r in ip if r["tag"] == f"ip{db}"]
        x = col(rr, "tau_over_N")
        band(axs[0], x, col(rr, "C_sigma"), col(rr, "C_sigma_err"), DBC[db], rf"$\Delta\beta={db}$")
        band(axs[1], x, col(rr, "m_end_low"), col(rr, "m_end_low_err"), DBC[db], rf"end of low-$\beta$ half, $\Delta\beta={db}$")
        band(axs[1], x, col(rr, "m_end_high"), col(rr, "m_end_high_err"), DBC[db], rf"end of high-$\beta$ half, $\Delta\beta={db}$", ls="--", marker="s")
    axs[1].axhline(0.3018, color="gray", lw=0.8, ls=":", label=r"static $\beta_0$")
    for ax in axs:
        ax.set_xscale("log")
        ax.set_xlabel(r"drive period $\tau/N$")
        ax.legend(fontsize=6.5, frameon=False)
    axs[0].set_ylabel(r"sign memory $C_\sigma=\langle\sigma_j\sigma_{j+1}\rangle$")
    axs[1].set_ylabel(r"$\langle|m|\rangle$")
    fig.tight_layout()
    save(fig, "FC6_inphase_drive.png",
         "In-phase drive beta1 = beta2 = beta0 -+ Delta beta (low half first), N = 100, 3 seeds: (a) sign memory C_sigma of the leg "
         "(telegraph m* = 0.25) at the ends of consecutive low-beta halves, (b) <|m|> at the end of the low and the high half; dotted: static "
         "beta0 value. Min C_sigma: " + ", ".join(f"dbeta {db}: {min(float(r['C_sigma']) for r in ip if r['tag'] == f'ip{db}'):.2f}" for db in ("0.05", "0.1")) + ".")

# ---------------------------------------------------------------- FC7: first passage and the two-state chain
fig, axs = plt.subplots(1, 2, figsize=(9.2, 3.4))
for db in ("0.05", "0.1"):
    ts = np.sort(np.array([float(r["t_switch"]) for r in fp if r["dbeta"] == db and r["tau"] == "3000"]))
    g = np.linspace(0, 1500, 301)
    axs[0].plot(g / 100, [np.mean(ts <= v) for v in g], color=DBC[db], lw=1.2, label=rf"$\Delta\beta={db}$ ({len(ts)} halves)")
    rr = [r for r in q1 if r["dbeta"] == db]
    Ps, Pb = col(rr, "Psw_m0.25"), np.nan_to_num(col(rr, "Pback_m0.25"))
    stay = (1 - Pb) * (1 - Ps) + Pb * Pb
    x = col(rr, "tau_over_N")
    axs[1].plot(x, col(rr, "C1"), "o-", ms=3.5, lw=1, color=DBC[db], label=rf"measured $C_1$, $\Delta\beta={db}$")
    axs[1].plot(x, 2 * stay - 1, "--", lw=1, color=DBC[db], label=rf"two-state chain, $\Delta\beta={db}$")
axs[0].set_xlabel(r"time since the reversal $t/N$")
axs[0].set_ylabel(r"$F(t)$ = fraction switched")
axs[1].set_xscale("log")
axs[1].set_xlabel(r"drive period $\tau/N$")
axs[1].set_ylabel(r"period-to-period correlation of $Q_{\rm dyn}$")
for ax in axs:
    ax.legend(fontsize=6.5, frameon=False)
fig.tight_layout()
save(fig, "FC7_first_passage_two_state.png",
     "(a) First-passage distribution F(t) of the switch from the disfavoured leg after a reversal, N = 100, tau/N = 30 (fine series, "
     "100 samples per period, telegraph m* = 0.25). (b) Correlation C1 of consecutive Q_dyn (points) and the two-state half-period "
     "chain 1 - 2 P(leg changes over a period) from the measured P_sw, P_back (dashed).")

# ---------------------------------------------------------------- FC8 + GIF: one period
tau = 5000
T, arr, j, m = P.sc1_period(tau, 0.1)
n1a = (arr == 1).sum(axis=2)
n2a = (arr == 2).sum(axis=2)
tt = (T[j] - T[j][0]) / tau
frames = np.linspace(0, arr.shape[1] - 1, 6).astype(int)
fig = plt.figure(figsize=(9.2, 4.2))
gs = fig.add_gridspec(6, 2, width_ratios=(2.2, 1))
for r_, f in enumerate(frames):
    ax = fig.add_subplot(gs[r_, 0])
    ax.imshow(np.where(arr[j, f] == 1, 1.0, np.where(arr[j, f] == 2, -1.0, 0.0))[None, :], aspect="auto", cmap=CMAP, vmin=-1, vmax=1,
              extent=(0.5, 200.5, 0, 1))
    ax.set_yticks([])
    ax.set_ylabel(rf"${tt[f]:.2f}\tau$", rotation=0, labelpad=18, fontsize=7)
    if r_ < 5:
        ax.set_xticks([])
    else:
        ax.set_xlabel("site $i$")
ax = fig.add_subplot(gs[:, 1])
ax.plot(n1a.mean(axis=0), n2a.mean(axis=0), color="gray", lw=1, label="mean over 500 periods")
ax.plot(n1a[j], n2a[j], color="C3", lw=0.6, label="this period")
ax.plot(n1a[j, frames], n2a[j, frames], "ko", ms=3)
ax.set_xlabel(r"$n_1$")
ax.set_ylabel(r"$n_2$")
ax.legend(fontsize=6.5, frameon=False)
fig.tight_layout()
save(fig, "FC8_one_period_storyboard.png",
     f"One period at N = 200, Delta beta = 0.1, tau = {tau}, beta0 = 0.275 (stage-13 SC1 seed 0, period {j} chosen by the A.6 rule): "
     "lattice at six phases (red species 1, blue species 2, white empty) and the (n1, n2) path of this period with the mean loop.")

if "--anim" in sys.argv:
    from matplotlib.animation import FuncAnimation, PillowWriter
    fr = np.linspace(0, arr.shape[1] - 1, 100).astype(int)
    fig = plt.figure(figsize=(7.2, 4.4))
    gs = fig.add_gridspec(2, 2, height_ratios=(1, 3))
    a0 = fig.add_subplot(gs[0, :])
    a1 = fig.add_subplot(gs[1, 0])
    a2 = fig.add_subplot(gs[1, 1])
    im = a0.imshow(np.zeros((1, 200)), aspect="auto", cmap=CMAP, vmin=-1, vmax=1, extent=(0.5, 200.5, 0, 1))
    a0.set_yticks([])
    a0.set_xlabel("site $i$")
    mm = (n1a[j] - n2a[j]) / 200
    a1.plot(tt, mm, color="C3", lw=0.8)
    b1 = np.where(tt < 0.5, P.B0 - 0.1, P.B0 + 0.1)
    a1b = a1.twinx()
    a1b.plot(tt, b1, color="C0", lw=0.8, ls="--")
    a1b.plot(tt, 2 * P.B0 - b1, color="C2", lw=0.8, ls=":")
    a1b.set_ylabel(r"$\beta_1$ (dashed), $\beta_2$ (dotted)")
    dot1, = a1.plot([], [], "ko", ms=4)
    a1.set_xlabel(r"phase $t/\tau$")
    a1.set_ylabel(r"$m=(n_1-n_2)/N$")
    a2.plot(n1a.mean(axis=0), n2a.mean(axis=0), color="gray", lw=1)
    a2.plot(n1a[j], n2a[j], color="C3", lw=0.5)
    dot2, = a2.plot([], [], "ko", ms=4)
    a2.set_xlabel(r"$n_1$")
    a2.set_ylabel(r"$n_2$")
    fig.tight_layout()

    def upd(k):
        f = fr[k]
        im.set_data(np.where(arr[j, f] == 1, 1.0, np.where(arr[j, f] == 2, -1.0, 0.0))[None, :])
        dot1.set_data([tt[f]], [mm[f]])
        dot2.set_data([n1a[j, f]], [n2a[j, f]])
        return im, dot1, dot2
    an = FuncAnimation(fig, upd, frames=len(fr), blit=False)
    gp = os.path.join(OUT, "AN1_one_period_N200_db0.1_tau5000.gif")
    an.save(gp, writer=PillowWriter(fps=10), dpi=100)
    plt.close(fig)
    shutil.copyfile(gp, os.path.join(COLL, os.path.basename(gp)))
    CAP.append(f"{os.path.basename(gp)}: animation of the FC8 period, 100 frames at 10 fps: lattice (top), m(t) with beta1, beta2 "
               f"(left), (n1, n2) path and mean loop (right); size {os.path.getsize(gp) / 1e6:.1f} MB.")

with open(os.path.join(P.DATA, "fig_summary_protB.txt"), "w", newline="\n", encoding="utf-8") as f:
    f.write(f"# fig_protB.py (protB.py {P.VERSION}): captions written from the data\n\n" + "\n\n".join(CAP) + "\n")
print("figures:", len(CAP))
