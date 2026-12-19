"""fig_existing.py - stage 17 figures FE1-FE8 (EXISTING_FIGURES.md) -> figures/*.png (300 dpi) and
captions written from the data -> data/fig_summary_existing.txt.

Needs `py -3.12 existing.py analyse` first.   py -3.12 fig_existing.py
--report: only FE6 at print size -> figures/report/flip_N.png.
Rules: axis labels with units, legends, light bands instead of error bars, no text in the plot area.
"""

import os
for _v in ("OMP_NUM_THREADS", "MKL_NUM_THREADS", "OPENBLAS_NUM_THREADS"):
    os.environ[_v] = "1"

import math
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.ticker import FixedLocator, NullFormatter, ScalarFormatter

import existing as E
import test_existing as T

FIG = os.path.join(E.HERE, "figures")
REPORT_DIR = os.path.join(E.CODE, "..", "figures", "report")
# Report copy (--report): drawn 1:1 at its print width [inches]; reads saved data only, writes only figures/report/<name>.png.
REPORT_RC = {"font.size": 7, "axes.labelsize": 7, "axes.titlesize": 7, "xtick.labelsize": 6.5, "ytick.labelsize": 6.5,
             "legend.fontsize": 6.5, "axes.linewidth": 0.6, "xtick.major.width": 0.6, "ytick.major.width": 0.6,
             "xtick.minor.width": 0.4, "ytick.minor.width": 0.4, "axes.labelpad": 2, "legend.handlelength": 1.6}
CAP = []
COL = ["#1f5fa8", "#c2492f", "#2a8a4a", "#8a5aa8", "#b8860b", "#555555"]


def plain_log_ticks(axis, ticks):
    """Plain numbers at the given positions of a log axis (no small exponents)."""
    axis.set_major_locator(FixedLocator(ticks)); axis.set_major_formatter(ScalarFormatter())
    axis.set_minor_formatter(NullFormatter())


def band(ax, x, y, e, c, label, marker="o", ms=3, lw=1.2):
    x, y, e = map(np.asarray, (x, y, e))
    ax.fill_between(x, y - e, y + e, color=c, alpha=0.2, lw=0)
    ax.plot(x, y, marker=marker, ms=ms, lw=lw, color=c, label=label)


def save(fig, name, caption):
    os.makedirs(FIG, exist_ok=True)
    fig.tight_layout()
    fig.savefig(os.path.join(FIG, name + ".png"), dpi=300)
    plt.close(fig)
    CAP.append(f"{name}: {caption}")


def fe1(R):
    e = R["e14"]
    fig, ax = plt.subplots(figsize=(6.4, 4.2))
    for c, N in zip(COL, (50, 100, 200, 300, 400)):
        rows = e["byN"][N]
        band(ax, [r["tau"] / N for r in rows], [r["Jtot"][0] for r in rows], [r["Jtot"][1] for r in rows], c,
             f"N = {N}, Δβ = 0.1")
    r2 = e["rows"]["DR2"]
    band(ax, [r["tau"] / 200 for r in r2], [r["Jtot"][0] for r in r2], [r["Jtot"][1] for r in r2], COL[5],
         "N = 200, Δβ = 0.05", marker=".")
    ax.axhline(e["R1"]["Jtot"][0], color="k", ls="--", lw=1, label="static β₀ (τ → 0 limit)")
    ax.axhline(e["jinf"][0.1][0], color="k", ls=":", lw=1, label="static (0.175, 0.375) (τ → ∞, Δβ = 0.1)")
    ax.axhline(e["jinf"][0.05][0], color=COL[5], ls=":", lw=1, label="static (0.225, 0.325) (τ → ∞, Δβ = 0.05)")
    ax.set_xscale("log")
    ax.set_xlabel("τ/N (period per site, inverse bulk hop rate)")
    ax.set_ylabel("throughput J₁ + J₂ (particles per unit time)")
    ax.legend(fontsize=7, loc="lower left")
    last = e["rows"]["DR1"][-1]
    save(fig, "FE1_throughput", "Total exit current J1 + J2 against tau/N for the square-wave drive, beta0 = 0.275, "
         f"stage-9 runs (DR1, DR3: dbeta = 0.1, N = 50-400; DR2: dbeta = 0.05, N = 200; 2-6 seeds, bands = larger of "
         f"block and seed error). Lines: static beta0 = {e['R1']['Jtot'][0]:.4f} (R1), static asymmetric "
         f"{e['jinf'][0.1][0]:.4f} / {e['jinf'][0.05][0]:.4f} (DR7). The drive lowers the throughput: "
         f"{e['rows']['DR5'][0]['Jtot'][0]:.4f} at tau = 0.5, a plateau near 0.31 for tau/N = 0.25-10, then "
         f"{last['Jtot'][0]:.4f} at tau/N = 50 (dbeta 0.1); curves for N = 50-400 agree within rms 0.002 in tau/N.")


def fe2(R):
    e = R["e18"]
    fig, ax = plt.subplots(figsize=(5.6, 4.0))
    for c, db in zip(COL, (0.1, 0.05)):
        rr = [r for r in e["rows"] if r[0] == db and np.isfinite(r[3])]
        u = np.array([r[1] for r in rr], float) ** -0.5
        band(ax, u, [r[3] for r in rr], [r[4] for r in rr], c, f"KMC, Δβ = {db:g}")
    c, ec, b, eb, chi = e["fit_sqrt"]
    uu = np.linspace(0, 0.15, 50)
    ax.plot(uu, c + b * uu, color=COL[0], ls="--", lw=1, label=f"fit c + b N^-1/2 (Δβ = 0.1), c = {c:.2f}")
    ax.axhline(5.823, color="k", ls=":", lw=1, label="mean field (Δβ = 0.1)")
    ax.axhline(2 / 0.298, color=COL[2], ls="-.", lw=1, label="2/v, shock speed v = 0.298")
    ax.axhline(5.0, color=COL[5], ls="--", lw=0.8, label="[YY] text value 5")
    ax.set_xlabel("N^-1/2")
    ax.set_ylabel("hysteresis onset τ_c/N")
    ax.set_xlim(0, 0.15)
    ax.legend(fontsize=7)
    r1 = [r for r in e["rows"] if r[0] == 0.1]
    save(fig, "FE2_onset_vs_N", "Hysteresis onset tau_c/N (stage-9 D29 rule: zero of a line through the points with "
         "0.002 <= A/N^2 <= 0.01, one-lobe area) against N^-1/2. dbeta = 0.1: " +
         ", ".join(f"{r[3]:.2f} (N = {r[1]})" for r in r1) +
         f"; fit c + b N^-1/2: c = {c:.2f} +- {ec:.2f}, chi2/dof {chi:.2f}. dbeta = 0.05: " +
         ", ".join(f"{r[3]:.2f} (N = {r[1]})" for r in e["rows"] if r[0] == 0.05) +
         " (N = 50, 400 from new runs EX3, 3 seeds). Bands: larger of fit and bootstrap error.")


def fe3(R):
    e = R["e37"]
    fig, ax = plt.subplots(figsize=(6.4, 4.2))
    for c, fam, db in ((COL[0], "DR1", 0.1), (COL[1], "DR2", 0.05)):
        rr = [r for r in e["rows"] if r[0] == fam]
        band(ax, [r[4] for r in rr], [r[7] for r in rr], [r[8] for r in rr], c, f"F₁, N = 200, Δβ = {db:g}")
        band(ax, [r[4] for r in rr], [r[11] for r in rr], [r[12] for r in rr], c, f"F_tot, N = 200, Δβ = {db:g}",
             marker=".")
    st = e["static"]["R1"]
    ax.axhline(st["F1"][0], color="k", ls="--", lw=1, label="F₁ static β₀ (N = 200)")
    ax.axhline(1, color="k", ls=":", lw=0.8, label="Poisson (F = 1)")
    ax.axvline(6.64, color=COL[2], ls="-.", lw=1, label="hysteresis onset (Δβ = 0.1)")
    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.set_xlabel("τ/N")
    ax.set_ylabel("Fano factor Var Q / ⟨Q⟩ (window 10⁶)")
    ax.legend(fontsize=7, loc="lower left")
    rr = [r for r in e["rows"] if r[0] == "DR1"]
    save(fig, "FE3_fano", "Fano factor of the exit counts in windows of 10^6 time units (20 blocks per run, seed means "
         "removed, 2-6 seeds), species 1 (F1) and total (F_tot), N = 200, beta0 = 0.275. Static beta0: F1 = "
         f"{st['F1'][0]:.0f} +- {st['F1'][1]:.0f}, F_tot = {st['Ftot'][0]:.2f}. F1 is large while CP flips are free "
         f"(telegraph noise), has a minimum near tau/N = 1.7, falls below 10 near the onset and reaches "
         f"{rr[-1][7]:.1f} at tau/N = 50; F_tot stays sub-Poissonian (0.3-1.4) at all tau.")


def fe4(R):
    s = R["e20"]["sr"]
    fig, (a1, a2) = plt.subplots(1, 2, figsize=(9.0, 3.8))
    for c, tau in zip(COL, (28400.0, 113600.0)):
        keys = sorted(k for k in s if k[1] == 0.0025 and k[2] == tau)
        band(a1, [k[0] for k in keys], [s[k]["snr"][0] * 1e6 for k in keys], [s[k]["snr"][1] * 1e6 for k in keys],
             c, f"KMC, τ = {tau:g}")
        A = [s[k]["A1"] for k in keys]
        pr = [T.sr_pred(R, k[0], tau, 0.0025) for k in keys]
        band(a2, [k[0] for k in keys], [x[0] for x in A], [x[1] for x in A], c, f"KMC A₁, τ = {tau:g}")
        a2.plot([k[0] for k in keys], [p[0] for p in pr], color=c, ls="--", lw=1, label=f"two-state theory, τ = {tau:g}")
    a1.set_xlabel("system size N")
    a1.set_ylabel("SNR at the drive frequency (10⁻⁶ per unit time)")
    a2.set_xlabel("system size N")
    a2.set_ylabel("response amplitude A₁ of n₁ − n₂ (particles)")
    a1.legend(fontsize=7)
    a2.legend(fontsize=7)
    save(fig, "FE4_stochastic_resonance", "System-size stochastic resonance: weak square wave h0 = 0.0025 "
         "(0.18 of the mean-field spinodal 0.0138), beta0 = 0.275, tau* = 28400 = pi tau_K(100) and 4 tau*, "
         "3 seeds. (a) SNR of d = n1 - n2 at the drive frequency (periodogram, 8-period segments) against N: an "
         "interior maximum at N* = 58 +- 7 (tau*) and 105 +- 8 (4 tau*). (b) First-harmonic amplitude A1 with the "
         "two-state prediction from the measured tau_K(N), leg value x_m(N) and kappa ~ N^1.00 (no free parameter).")


def fe5(R):
    w = R["e37"]["windows"]
    fig, ax = plt.subplots(figsize=(5.6, 4.0))
    for c, k in zip(COL, [(100, 0.275, 0.275), (100, 0.1, 165.9), (100, 0.1, 753.7), (100, 0.1, 1607.0),
                          (100, 0.1, 5000.0)]):
        ws = w[k]
        lab = "static β₀" if k[1] == 0.275 else f"τ = {k[2]:g}"
        band(ax, [x["Tw"] for x in ws], [x["F1"][0] for x in ws], [x["F1"][1] for x in ws], c, lab)
    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.set_xlabel("window length T_w (time units)")
    ax.set_ylabel("Fano factor F₁(T_w)")
    ax.legend(fontsize=7)
    save(fig, "FE5_fano_windows", "Species-1 Fano factor against the window length, N = 100, beta0 = 0.275, "
         "dbeta = 0.1 (EX2, 3 seeds, blocks of whole periods). Fast drives and the static state keep rising up to "
         "the largest window (lower bounds); above the onset F1 is flat from T_w ~ tau.")


def fe6(R, report=False):
    c = R["e20"]["cal"]
    Ns = list(E.EX4_NS)
    fig, (a1, a2) = plt.subplots(1, 2, figsize=(3.40, 2.3) if report else (9.0, 3.8))
    size = {"ms": 2.5, "lw": 0.9} if report else {}
    tk = np.array([c[(N, 0.0)]["tauK"] for N in Ns])
    band(a1, Ns, tk[:, 0], tk[:, 1], COL[0], "KMC (EX4)", **size)
    z = R["e20"]["z"][0]
    a1.plot(Ns, tk[3, 0] * (np.array(Ns) / 100) ** z, "k--", lw=0.8 if report else 1, label=f"power law N^{z:.2f}")
    a1.set_xscale("log")
    a1.set_yscale("log")
    a1.set_xlabel("N")
    a1.set_ylabel("flip time τ_K (mean residence, time units)")
    a1.legend(fontsize=6.5 if report else 7)
    kp, kN = R["e20"]["kappa"], R["e20"]["kN"]
    band(a2, kN, kp[:, 0], kp[:, 1], COL[1], "KMC, h = 0.01", **size)
    g = R["e20"]["gamma"]
    a2.plot(kN, g[3] * np.array(kN, float) ** g[0], "k--", lw=0.8 if report else 1, label=f"fit N^{g[0]:.2f}")
    a2.set_xscale("log")
    a2.set_yscale("log")
    a2.set_xlabel("N")
    a2.set_ylabel("rate sensitivity κ (per unit h)")
    a2.legend(fontsize=6.5 if report else 7)
    if report:
        plain_log_ticks(a1.xaxis, [40, 60, 100, 140])
        plain_log_ticks(a1.yaxis, [2000, 5000, 10000, 20000])
        plain_log_ticks(a2.xaxis, [40, 60, 80, 120])
        plain_log_ticks(a2.yaxis, [70, 100, 150, 200])
        a1.set_ylabel("flip time τ_K\n(mean residence, time units)")
        a1.set_ylim(1300, 70000); a2.set_ylim(60, 330)           # room for the legends above the data
        for a in (a1, a2):
            a.legend(loc="upper left", borderaxespad=0.2)
        fig.tight_layout(pad=0.3)
        fig.savefig(os.path.join(REPORT_DIR, "flip_N.png"), dpi=300)
        return
    a = R["e20"]["a"]
    save(fig, "FE6_flip_calibration", "Calibration at beta0 = 0.275 (EX4, static, 3 seeds, T = 2e6): (a) flip time "
         f"tau_K (residences between +-0.2 N) against N; power law z = {z:.2f} (chi2/dof {R['e20']['z'][2]:.1f}) fits, "
         f"an exponential does not (chi2/dof {a[2]:.0f}). (b) kappa = ln(T+/T-)/(2h) at h = 0.01, slope {g[0]:.2f}.")


def fe7(R):
    fig, ax = plt.subplots(figsize=(5.6, 4.0))
    o = list(E.ex_outs("EX5_N100_h0.0025_tau28400_", series=True).values())
    T = []
    for x in o:
        s = x["series"]
        p, m = E.residences(s[:, 0], s[:, 1] - s[:, 2], 0.2 * 100)
        T += list(p) + list(m)
    ax.hist(np.array(T) / 28400, bins=np.linspace(0, 3, 31), density=True, color=COL[0], alpha=0.6,
            label="weak drive h₀ = 0.0025, N = 100, τ = 28400")
    ax.set_xlabel("residence time / τ")
    ax.set_ylabel("probability density (per unit residence/τ)")
    ax.legend(fontsize=7)
    save(fig, "FE7_residence_times", f"Residence-time distribution of d = n1 - n2 between the thresholds +-0.2 N in "
         f"units of the period, N = 100, h0 = 0.0025, tau = 28400 (EX5, 3 seeds, {len(T)} residences). "
         "Short residences (0.1-0.3 tau, unsynchronised flips) dominate; a secondary bump at 0.4-0.6 tau and a "
         "weak one near 1.3 tau (odd multiples of tau/2) show partial synchronisation with the drive.")


def fe8(R):
    e = R["e37"]
    fig, ax = plt.subplots(figsize=(5.6, 4.0))
    for c, case in zip(COL, ("static", "tau30", "tau120")):
        ws = e["ex1"][case]
        band(ax, [w["Tw"] for w in ws], [w["F1"][0] for w in ws], [w["F1"][1] for w in ws], c, f"KMC, {case}")
        ax.axhline(e["exact"][case][2], color=c, ls="--", lw=1, label=f"exact, {case}")
    ax.set_xscale("log")
    ax.set_xlabel("window length T_w (time units)")
    ax.set_ylabel("Fano factor F₁")
    ax.legend(fontsize=7)
    save(fig, "FE8_fano_exact_N6", "N = 6 validation: KMC species-1 Fano factor (EX1, 4 seeds, T = 1e6) against the "
         "exact lambda''(0)/lambda'(0) of the tilted generator / one-period map: " +
         ", ".join(f"{k} {v[2]:.4f}" for k, v in e["exact"].items()) + " (static beta0; dbeta = 0.1, tau = 30, 120).")


def main():
    R = E.results()
    if "--report" in sys.argv:
        os.makedirs(REPORT_DIR, exist_ok=True)
        with plt.rc_context(REPORT_RC):
            fe6(R, report=True)
        return
    for f in (fe1, fe2, fe3, fe4, fe5, fe6, fe7, fe8):
        f(R)
    with open(os.path.join(E.DATA, "fig_summary_existing.txt"), "w", encoding="utf-8", newline="\n") as fh:
        fh.write("\n\n".join(CAP) + "\n")
    print(len(CAP), "figures")


if __name__ == "__main__":
    main()
