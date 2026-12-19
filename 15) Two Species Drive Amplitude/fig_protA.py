"""fig_protA.py - stage 15 part 2 figures FB1-FB3 (E34, E9) from SP1/SP2 (FB4-FB6 need the E10/E41 runs).
Output: figures/FB*.png (300 dpi) and data/fig_summary_protA.txt (numbers for the captions).
Run: py -3.12 fig_protA.py
--report: only FB3 at print size -> figures/report/beta0.png."""
import os
for _v in ("OMP_NUM_THREADS", "MKL_NUM_THREADS", "OPENBLAS_NUM_THREADS"):
    os.environ.setdefault(_v, "1")
import csv
import sys
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import LogNorm
from matplotlib.ticker import FixedLocator, NullFormatter, ScalarFormatter
import protA as P
import an_protA as AN

OUT = os.path.join(P.HERE, "figures"); os.makedirs(OUT, exist_ok=True)
REPORT = "--report" in sys.argv
REPORT_DIR = os.path.join(P.HERE, "..", "..", "figures", "report")
# Report copy (--report): drawn 1:1 at its print width [inches]; reads saved data only, writes only figures/report/<name>.png.
REPORT_RC = {"font.size": 7, "axes.labelsize": 7, "axes.titlesize": 7, "xtick.labelsize": 6.5, "ytick.labelsize": 6.5,
             "legend.fontsize": 6.5, "axes.linewidth": 0.6, "xtick.major.width": 0.6, "ytick.major.width": 0.6,
             "xtick.minor.width": 0.4, "ytick.minor.width": 0.4, "axes.labelpad": 2, "legend.handlelength": 1.6}
S = open(os.devnull if REPORT else os.path.join(P.DATA, "fig_summary_protA.txt"), "w", encoding="utf8")
def note(s): S.write(s + "\n")

def curve(rows, key, v):
    rr = sorted([r for r in rows if abs(r[key] - v) < 1e-9], key=lambda r: r["tau"])
    return (np.array([r["tau_over_N"] for r in rr]), np.array([r["Q"] for r in rr]), np.array([r["A"] for r in rr]),
            np.array([r["A_err"] for r in rr]), np.array([r["spread"] for r in rr]), np.array([r["spread_err"] for r in rr]))

def plain_log_ticks(axis, ticks):
    """Plain numbers at the given positions of a log axis (no small exponents)."""
    axis.set_major_locator(FixedLocator(ticks)); axis.set_major_formatter(ScalarFormatter())
    axis.set_minor_formatter(NullFormatter())

def mf_lines(b0, db):
    cl = P.mf_classes(b0, db); ts = sorted(cl)
    return [(a / P.N, b / P.N) for a, b in zip(ts[:-1], ts[1:]) if cl[a] != cl[b]]

def saved_boundary():
    """[(beta0, boundary values)] of SP2 from data/boundary_protA.csv (an_protA.py), no new fit."""
    with open(os.path.join(P.DATA, "boundary_protA.csv")) as fh:
        rr = [r for r in csv.DictReader(l for l in fh if not l.startswith("#")) if r["family"] == "SP2"]
    num = lambda t: float(t) if t else None
    return [(float(r["value"]), {"x0": num(r["onset_x0"]), "x0_err": num(r["onset_err"]), "half": num(r["half_order"]),
                                 "A_sat": float(r["A_sat"]), "Q_max": float(r["Q_max"])}) for r in rr]

def fb3(report=False):
    """FB3: order parameter, onset and saturated area against beta0 (SP2)."""
    rows2 = AN.read_sum("SP2")
    if report:
        fig, axs = plt.subplots(2, 2, figsize=(3.46, 3.5)); axs = axs.ravel()
    else:
        fig, axs = plt.subplots(1, 3, figsize=(10.5, 3.4))
    lw, ms = (0.9, 2.5) if report else (1.3, 4)
    lw2 = 0.9 if report else plt.rcParams["lines.linewidth"]
    cols2 = plt.cm.plasma(np.linspace(0.05, 0.85, len(P.E9_B0)))
    for c, b0 in zip(cols2, P.E9_B0):
        x, Q, A, eA, sp, esp = curve(rows2, "beta0", b0)
        axs[0].plot(x, Q, "-", color=c, lw=lw, label=rf"$\beta_0={b0:g}$")
    axs[0].set_xscale("log"); axs[0].set_xlabel(r"$\tau/N$"); axs[0].set_ylabel(r"order $Q$")
    if not report: axs[0].legend(fontsize=7, frameon=False)
    b = saved_boundary() if report else [(b0, AN.boundary([r for r in rows2 if abs(r["beta0"] - b0) < 1e-9])) for b0 in P.E9_B0]
    bb = [b0 for b0, d in b if d["x0"]]; xx = [d["x0"] for b0, d in b if d["x0"]]; ee = [d["x0_err"] for b0, d in b if d["x0"]]
    axs[1].fill_between(bb, np.array(xx) - ee, np.array(xx) + ee, color="C0", alpha=0.25, lw=0)
    axs[1].plot(bb, xx, "o-", color="C0", ms=ms, lw=lw2, label=r"onset $\tau_0/N$ (area fit)")
    hh = [(b0, d["half"]) for b0, d in b if d["half"]]
    axs[1].plot([a for a, _ in hh], [h for _, h in hh], "s--", color="C1", ms=ms, lw=lw2, label=r"$Q=Q_{\max}/2$")
    for b0 in P.E9_B0:
        for lo, hi in mf_lines(b0, 0.05):
            axs[1].plot([b0, b0], [lo, hi], color="red", lw=1.8 if report else 3, alpha=0.7, solid_capstyle="butt")
    axs[1].plot([], [], color="red", lw=1.8 if report else 3, alpha=0.7, label="MF class change")
    axs[1].axvline(0.3290, color="gray", ls=":", lw=1)
    axs[1].set_yscale("log"); axs[1].set_xlabel(r"mean exit rate $\beta_0$"); axs[1].set_ylabel(r"$\tau/N$")
    if not report: axs[1].legend(fontsize=7, frameon=False)
    axs[2].plot(P.E9_B0, [d["Q_max"] for b0, d in b], "o-", color="C2", ms=ms, lw=lw2)
    axs[2].plot(P.E9_B0, [d["A_sat"] / max(d2["A_sat"] for _, d2 in b) for b0, d in b], "^--", color="C3", ms=ms, lw=lw2)
    axs[2].axvline(0.3290, color="gray", ls=":", lw=1)
    axs[2].set_xlabel(r"mean exit rate $\beta_0$"); axs[2].set_ylabel(r"$Q(\tau_{\max})$ (circles), $A_{sat}/A_{sat}^{\max}$ (triangles)")
    if report:
        axs[2].set_ylabel("$Q(\\tau_{\\max})$ (circles),\n$A_{sat}/A_{sat}^{\\max}$ (triangles)")
        for ax in axs[1:3]: ax.set_xticks([0.25, 0.30, 0.35])
        plain_log_ticks(axs[0].xaxis, [1, 10, 50]); plain_log_ticks(axs[1].yaxis, [10, 20, 40])
        axs[3].set_axis_off()                                   # free cell: the two legends
        first = axs[3].legend(*axs[0].get_legend_handles_labels(), loc="upper center", ncol=2, frameon=False,
                               columnspacing=0.6, handlelength=1.1, handletextpad=0.4, borderpad=0)
        axs[3].add_artist(first)
        axs[3].legend(*axs[1].get_legend_handles_labels(), loc="lower center", frameon=False)
        fig.tight_layout(pad=0.3); fig.savefig(os.path.join(REPORT_DIR, "beta0.png"), dpi=300); plt.close(fig)
        return b
    fig.tight_layout(); fig.savefig(os.path.join(OUT, "FB3_beta0_dependence.png"), dpi=300); plt.close(fig)
    return b

if REPORT:
    os.makedirs(REPORT_DIR, exist_ok=True)
    with plt.rc_context(REPORT_RC):
        fb3(report=True)
    sys.exit()

rows1 = AN.read_sum("SP1")
# -------------------------------------------------------------- FB1 phase diagram (Q map)
xs = np.geomspace(0.5, 50, 80)
Z = []
for db in P.E34_DB:
    x, Q, *_ = curve(rows1, "dbeta", db)
    Z.append(np.interp(np.log(xs), np.log(x), Q))
Z = np.array(Z)
fig, ax = plt.subplots(figsize=(5.6, 4.0))
dbe = np.array(P.E34_DB); dedge = np.concatenate([[dbe[0] - 0.01], 0.5 * (dbe[1:] + dbe[:-1]), [dbe[-1] + 0.01]])
xedge = np.geomspace(0.5 * 0.95, 50 * 1.05, 81)
m = ax.pcolormesh(xedge, dedge, Z, cmap="viridis", vmin=0, vmax=0.65, shading="flat")
cb = fig.colorbar(m, ax=ax); cb.set_label(r"order $Q=\langle|n_1-n_2|\rangle/N$")
ons = [(db, AN.boundary([r for r in rows1 if abs(r["dbeta"] - db) < 1e-9])) for db in P.E34_DB]
d0 = [d for d, b in ons if b["x0"]]; x0 = [b["x0"] for d, b in ons if b["x0"]]; e0 = [b["x0_err"] for d, b in ons if b["x0"]]
ax.plot(x0, d0, "o-", color="white", ms=4, lw=1.2, label=r"hysteresis onset $\tau_0/N$ (area fit)")
dh = [d for d, b in ons if b["half"]]; xh = [b["half"] for d, b in ons if b["half"]]
ax.plot(xh, dh, "s--", color="orange", ms=4, lw=1.2, label=r"$Q=Q_{\max}/2$")
for db in P.E34_DB:
    for lo, hi in mf_lines(P.B0, db):
        ax.plot([lo, hi], [db, db], color="red", lw=2.5, alpha=0.8, solid_capstyle="butt")
ax.plot([], [], color="red", lw=2.5, label="mean-field class change")
ax.set_xscale("log"); ax.set_xlabel(r"period over system size, $\tau/N$"); ax.set_ylabel(r"drive amplitude $\Delta\beta$")
ax.legend(fontsize=7, loc="lower left", frameon=True, framealpha=0.9)
fig.tight_layout(); fig.savefig(os.path.join(OUT, "FB1_phase_diagram.png"), dpi=300); plt.close(fig)
note("FB1: onset x0 (area fit) = " + ", ".join(f"dbeta {d:g}: {x:.2f}+-{e:.2f}" for d, x, e in zip(d0, x0, e0)) + "; Q=Qmax/2 at " + ", ".join(f"{d:g}: {x:.1f}" for d, x in zip(dh, xh)))

# -------------------------------------------------------------- FB2 area curves + re-entrance panel
fig, axs = plt.subplots(1, 2, figsize=(9.2, 3.8))
cols = plt.cm.viridis(np.linspace(0.05, 0.9, len(P.E34_DB)))
for c, db in zip(cols, P.E34_DB):
    x, Q, A, eA, sp, esp = curve(rows1, "dbeta", db)
    ok = np.isfinite(A) & (A > 2 * eA)                  # only significant area values (|A| > 2 sigma)
    axs[0].plot(x[ok], A[ok], "-", color=c, lw=1.3, label=rf"$\Delta\beta={db:g}$")
    axs[0].fill_between(x[ok], np.maximum(A[ok] - eA[ok], 1e-3), A[ok] + eA[ok], color=c, alpha=0.2, lw=0)
axs[0].set_xscale("log"); axs[0].set_yscale("log"); axs[0].set_xlabel(r"$\tau/N$"); axs[0].set_ylabel(r"one-lobe hysteresis area $|A|$")
axs[0].legend(fontsize=7, frameon=False)
for c, db in ((cols[-3], 0.08), (cols[-2], 0.10), (cols[-1], 0.12)):
    x, Q, A, eA, sp, esp = curve(rows1, "dbeta", db)
    axs[1].plot(x, sp, "-", color=c, lw=1.3, label=rf"$\Delta\beta={db:g}$ (KMC)")
    axs[1].fill_between(x, sp - esp, sp + esp, color=c, alpha=0.25, lw=0)
for lo, hi in mf_lines(P.B0, 0.12):
    axs[1].axvspan(lo, hi, color="red", alpha=0.12, lw=0)
axs[1].plot([], [], color="red", alpha=0.3, lw=6, label=r"mean field $\Delta\beta=0.12$: class change")
axs[1].set_xscale("log"); axs[1].set_xlim(0.5, 12); axs[1].set_xlabel(r"$\tau/N$"); axs[1].set_ylabel(r"spread $\bar\Delta$")
axs[1].legend(fontsize=7, frameon=False)
fig.tight_layout(); fig.savefig(os.path.join(OUT, "FB2_area_and_reentrance.png"), dpi=300); plt.close(fig)
x, Q, A, eA, sp, esp = curve(rows1, "dbeta", 0.12)
i = np.argmin(sp[(x > 0.9) & (x < 3)]); xx = x[(x > 0.9) & (x < 3)]
note(f"FB2: dbeta 0.12 spread minimum {sp[(x > 0.9) & (x < 3)][i]:.1f} at tau/N = {xx[i]:.2f}; MF class changes at " + "; ".join(f"{a:.2f}-{b:.2f}" for a, b in mf_lines(P.B0, 0.12)))
# -------------------------------------------------------------- FB3 beta0 dependence
if os.path.exists(os.path.join(P.DATA, "SP2_summary.csv")):
    b = fb3()
    note("FB3: onset x0 = " + ", ".join(f"beta0 {b0:g}: " + (f"{d['x0']:.2f}+-{d['x0_err']:.2f}" if d["x0"] else "none") for b0, d in b) + "; Q(tau_max) = " + ", ".join(f"{d['Q_max']:.2f}" for _, d in b))

# -------------------------------------------------------------- FB4/FB5: sine vs square (E10)
def read_tab(name):
    return [{k: (float(v) if k not in ("kind",) else v) for k, v in r.items()} for r in csv.DictReader(l for l in open(os.path.join(P.DATA, name)) if not l.startswith("#"))]

if os.path.exists(os.path.join(P.DATA, "SP3_summary.csv")):
    r3 = read_tab("SP3_summary.csv")
    def sel(kind, a):
        return sorted([r for r in r3 if r["kind"] == kind and abs(r["amp"] - a) < 1e-9], key=lambda r: r["tau"])
    def loop(kind, a, tau):
        runs = [P.one_run(P.read(os.path.join(P.DATA, P.sp3_name(kind, a, tau, k) + ".csv")), P.N) for k in range(P.N_SEEDS)]
        n1 = np.mean([0.5 * (r["n1"] + np.roll(r["n2"], -50)) for r in runs], axis=0)
        n2 = np.mean([0.5 * (r["n2"] + np.roll(r["n1"], -50)) for r in runs], axis=0)
        return np.append(n1, n1[0]), np.append(n2, n2[0])
    fig, axs = plt.subplots(1, 3, figsize=(9.6, 3.4), sharex=True, sharey=True)
    for ax, tau in zip(axs, (260, 970, 3600)):
        x, y = loop("sq", 0.05, tau); ax.plot(x, y, "-", color="C1", lw=1.3, label=r"square, $\Delta\beta=0.05$")
        x, y = loop("sin", 0.0637, tau); ax.plot(x, y, "-", color="C0", lw=1.3, label=r"sine, amplitude $0.0637$")
        ax.set_title(rf"$\tau/N={tau / P.N:g}$", fontsize=9); ax.set_xlabel(r"$\langle n_1\rangle$")
    axs[0].set_ylabel(r"$\langle n_2\rangle$"); axs[0].legend(fontsize=7, frameon=False, loc="upper right")
    fig.tight_layout(); fig.savefig(os.path.join(OUT, "FB4_loops_sine_vs_square.png"), dpi=300); plt.close(fig)
    fig, axs = plt.subplots(1, 3, figsize=(10.0, 3.4))
    for kind, a, c, mk, lab in (("sq", 0.05, "C1", "s", r"square $0.05$"), ("sin", 0.0637, "C0", "o", r"sine $0.0637$"), ("sin", 0.10, "C3", "^", r"sine $0.10$"), ("sin", 0.05, "C2", "v", r"sine $0.05$")):
        s_ = sel(kind, a); x = np.array([r["tau_over_N"] for r in s_])
        h1 = np.array([r["H1"] for r in s_]); e1 = np.array([r["H1_err"] for r in s_]); h3 = np.array([r["H3"] for r in s_]); e3 = np.array([r["H3_err"] for r in s_])
        axs[0].plot(x, np.maximum(h1, 1e-2), "-" + mk, color=c, ms=3, lw=1.2, label=lab); axs[0].fill_between(x, np.maximum(h1 - e1, 1e-2), h1 + e1, color=c, alpha=0.2, lw=0)
        axs[1].plot(x, np.maximum(h3, 1e-2), "-" + mk, color=c, ms=3, lw=1.2); axs[1].fill_between(x, np.maximum(h3 - e3, 1e-2), h3 + e3, color=c, alpha=0.2, lw=0)
        axs[2].plot(x, [r["spread"] for r in s_], "-" + mk, color=c, ms=3, lw=1.2)
    axs[0].set_ylabel(r"fundamental amplitude $A_1$ (sites)"); axs[1].set_ylabel(r"third harmonic $A_3$ (sites)"); axs[2].set_ylabel(r"spread $\bar\Delta$")
    for ax in axs:
        ax.set_xscale("log"); ax.set_xlabel(r"$\tau/N$")
    axs[0].set_yscale("log"); axs[1].set_yscale("log"); axs[0].legend(fontsize=7, frameon=False)
    fig.tight_layout(); fig.savefig(os.path.join(OUT, "FB5_harmonics_sine_vs_square.png"), dpi=300); plt.close(fig)
    pk = lambda kind, a: max(sel(kind, a), key=lambda r: r["H1"])
    note("FB4/FB5: peak A1 = " + "; ".join(f"{k}{a:g}: {pk(k, a)['H1']:.1f} at tau/N {pk(k, a)['tau_over_N']:.1f}" for k, a in (("sq", 0.05), ("sin", 0.0637), ("sin", 0.10), ("sin", 0.05)))
         + "; max A3/A1 (A1 > 5): " + "; ".join(f"{k}{a:g}: {max(r['H3'] / r['H1'] for r in sel(k, a) if r['H1'] > 5):.2f}" for k, a in (("sq", 0.05), ("sin", 0.0637), ("sin", 0.10))))

# -------------------------------------------------------------- FB6: FDT ratio (E41)
if os.path.exists(os.path.join(P.DATA, "SP5_fdt.csv")):
    r5 = read_tab("SP5_fdt.csv")
    om = np.array([r["omega"] for r in r5]); S5 = np.array([r["S"] for r in r5]); eS = np.array([r["S_err"] for r in r5])
    fig, axs = plt.subplots(1, 3, figsize=(10.2, 3.4))
    axs[0].fill_between(om, 0.5 * om * (S5 - eS), 0.5 * om * (S5 + eS), color="gray", alpha=0.3, lw=0); axs[0].plot(om, 0.5 * om * S5, "-k", lw=1.3, label=r"$\omega S(\omega)/2$")
    for h0, c in ((0.01, "C0"), (0.02, "C3")):
        im = np.array([r[f"im_chi_h{h0:g}"] for r in r5]); ei = np.array([r[f"err_im_h{h0:g}"] for r in r5])
        axs[0].fill_between(om, im - ei, im + ei, color=c, alpha=0.25, lw=0); axs[0].plot(om, im, "-o", color=c, ms=3, lw=1.2, label=rf"Im $\chi$, $h_0={h0:g}$")
        T = np.array([r[f"Teff_h{h0:g}"] for r in r5]); eT = np.array([r[f"Teff_err_h{h0:g}"] for r in r5])
        axs[1].fill_between(om, T - eT, T + eT, color=c, alpha=0.25, lw=0); axs[1].plot(om, T, "-o", color=c, ms=3, lw=1.2, label=rf"$h_0={h0:g}$")
        R = T / T[-1]; eR = np.abs(R) * np.hypot(eT / T, eT[-1] / T[-1])
        axs[2].fill_between(om, R - eR, R + eR, color=c, alpha=0.25, lw=0); axs[2].plot(om, R, "-o", color=c, ms=3, lw=1.2)
    axs[0].set_yscale("log"); axs[0].legend(fontsize=7, frameon=False); axs[0].set_ylabel(r"spectral side and response")
    axs[1].set_ylabel(r"$T_{\rm eff}(\omega)=\omega S/(2\,{\rm Im}\chi)$"); axs[1].set_yscale("log"); axs[1].legend(fontsize=7, frameon=False)
    axs[2].set_ylabel(r"$R(\omega)=T_{\rm eff}(\omega)/T_{\rm eff}(\omega_{\rm hi})$"); axs[2].axhline(1, color="gray", ls=":", lw=1)
    for ax in axs:
        ax.set_xscale("log"); ax.set_xlabel(r"angular frequency $\omega$ (1/time unit)")
    fig.tight_layout(); fig.savefig(os.path.join(OUT, "FB6_fdt_ratio.png"), dpi=300); plt.close(fig)
    T = np.array([r["Teff_h0.01"] for r in r5])
    note("FB6: Teff(h0=0.01) = " + ", ".join(f"{w_:.4f}:{x:.3g}" for w_, x in zip(om, T)))
S.close()
print(open(os.path.join(P.DATA, "fig_summary_protA.txt"), encoding="utf8").read())
