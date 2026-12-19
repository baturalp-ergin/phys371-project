"""fig_pulse.py - figures of stage 10 (response to a boundary pulse, [YY] Figs. 9-12):
TP9-TP12 with their check figures and the physics figure PP1.

Specification: PULSE_2SPECIES.md Part E (and the stage-9 figure standard, DRIVEN_FIGURES.md
section 0). Base rate B = 0.2675 (test P2, user decision 2026-11-30); runs PR1 (2 seeds x 5e4
periods), static references stage-8 R2 (B = 0.2675) and PR3 (B = 0.275).

  python fig_pulse.py              every figure, products and captions
  python fig_pulse.py --captions   only data/fig_summary_pulse.txt (test P18: regenerate, diff)

Reads the run files (never starts tasep2). The functions between "BEGIN COPY" and "END COPY"
are verbatim copies of stage-8 code (Part 0; test P1). Run with py -3.12.
"""

import csv
import math
import os
import sys

import numpy as np

import pulse as L
import test_pulse as T

VERSION = "1.0"
FIGS = os.path.join(L.HERE, "figures")
REF = os.path.join(L.HERE, "Ref Figures")
CAPTIONS = os.path.join(L.DATA, "fig_summary_pulse.txt")
FAM = "PR1"                                    # B = 0.2675, chosen by P2
T_FIG = (120.0, 300.0, 1500.0, 0.0)            # t = 0 is the end of the period, t = 10 000
N1_PAIR = (29, 64)                             # [YY] labels 30 and 65 read as n1 - 1 (P12)


# =============================================================================
# Copied verbatim from stage 8 (Part 0; test P1)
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
# Data (new code)
# =============================================================================

def tlabel(t):
    return "10 000" if t == 0 else f"{t:g}"


def delta_curves():
    """delta1(t) for t = 20 ... 1500 with P(n1, inf) (a) from the end-of-period strobe and
    (b) from the static run at B (seed-scatter errors): {variant: (t, raw, floor, err) x 3 parts}."""
    outs = T.family_outs(FAM)
    m_end, e_end = T.pooled_leg(outs, 0.0)
    legs = [L.leg_P(L.p_matrix(T.out_of(p))[0]) for p in T.static_paths(FAM)]
    m_st, e_st = np.mean(legs, 0), np.std(legs, 0, ddof=1) / math.sqrt(len(legs))
    ts = [t for t in L.STROBE if t > 0]
    res = {}
    for var, (mi, ei) in (("end", (m_end, e_end)), ("static", (m_st, e_st))):
        rows = [T.delta1_with_err(*T.pooled_leg(outs, t), mi, ei) for t in ts]
        res[var] = (np.array(ts), np.array([[x for p in r for x in p] for r in rows]))
    return res


def write_products():
    os.makedirs(L.DATA, exist_ok=True)
    outs = T.family_outs(FAM)
    with open(os.path.join(L.DATA, "TP9_P_n1_t_N100.csv"), "w", newline="\n") as f:
        f.write(f"# TP9: leg-normalised P(n1, t), N = 100, B = {L.BASES[FAM]:g}, pulse 100:0.535 of tau = 10 000, "
                f"pooled over {len(outs)} seeds x {L.PR_PERIODS} periods; written by fig_pulse.py {VERSION} "
                f"(pulse.py {L.VERSION})\n# pooled run files: "
                + ", ".join(os.path.basename(o["path"]) for o in outs) + "\n")
        w = csv.writer(f, lineterminator="\n")
        w.writerow(["t", "n1", "P", "error"])
        for t in T_FIG:
            m, e = T.pooled_leg(outs, t)
            for n1 in range(len(m)):
                w.writerow([tlabel(t).replace(" ", ""), n1, repr(float(m[n1])), repr(float(e[n1]))])
    d = delta_curves()
    with open(os.path.join(L.DATA, "TP12_delta1_t_N100.csv"), "w", newline="\n") as f:
        f.write("# TP12: delta1(t) = sum_n1 [P(n1, t) - P(n1, inf)]^2 ([YY] Eq. 2), parts n1 < 50, n1 > 50, all; "
                "raw, noise floor sum [Var P(n1, t) + Var P(n1, inf)], delta-method error; P(n1, inf) from the "
                "end-of-period strobe (end) or the static run at B (static, seed-scatter errors)\n")
        w = csv.writer(f, lineterminator="\n")
        w.writerow(["variant", "t"] + [f"{p}_{q}" for p in ("below50", "above50", "all")
                                         for q in ("raw", "floor", "err")])
        for var, (ts, a) in d.items():
            for t, row in zip(ts, a):
                w.writerow([var, f"{t:g}"] + [repr(float(x)) for x in row])
    return d


# =============================================================================
# Figures
# =============================================================================

def figure_TP9(check=False):
    plt = plt_setup()
    outs = T.family_outs(FAM)
    ref = T.read_ref("YY_fig9_digitized.csv") if check else {}
    fig, ax = plt.subplots(figsize=(5.4, 3.0), layout="constrained")
    for k, t in enumerate(T_FIG):
        m, e = T.pooled_leg(outs, t)
        n = np.arange(len(m))
        c = mpl_color(0.85 * k / (len(T_FIG) - 1))
        ax.fill_between(n, m - e, m + e, color=c, alpha=0.25, lw=0)
        ax.plot(n, m, "-", lw=1.2, color=c, label=rf"$t = {tlabel(t)}$")
        r = ref.get(f"t={tlabel(t).replace(' ', '')}")
        if check and r is not None:
            ax.plot(r[:, 0], r[:, 1], "--", lw=0.8, color="0.45")
    ax.set_xlim(0, 100)
    ax.set_ylim(0, None)
    ax.set_xlabel(r"$n_1$ (particles)")
    ax.set_ylabel(r"$P(n_1, t)$ (leg $n_2 < n_1$)")
    fig.legend(*ax.get_legend_handles_labels(), loc="outside right upper")
    name = os.path.join(REF, "YY_fig9_check.png") if check else os.path.join(FIGS, "TP9_kmc_P_n1_t_N100_YYfig9.png")
    fig.savefig(name)
    plt.close(fig)
    return name


def figure_rho(fig_no, n1, check=False):
    plt = plt_setup()
    outs = T.family_outs(FAM)
    ref = T.read_ref(f"YY_fig{fig_no}_digitized.csv") if check else {}
    fig, ax = plt.subplots(figsize=(5.4, 3.0), layout="constrained")
    for k, t in enumerate(T_FIG):
        rho, err = T.cond_at_err(outs, t, n1)
        i = np.arange(1, len(rho) + 1)
        c = mpl_color(0.85 * k / (len(T_FIG) - 1))
        ax.fill_between(i, rho - err, rho + err, color=c, alpha=0.25, lw=0)
        ax.plot(i, rho, "-", lw=1.1, color=c, label=rf"$t = {tlabel(t)}$")
        r = ref.get(f"t={tlabel(t).replace(' ', '')}")
        if check and r is not None:
            ax.plot(r[:, 0] + 1, r[:, 1], "--", lw=0.8, color="0.45")   # published i + 1 = our i
    ax.set_xlim(1, 100)
    ax.set_ylim(0, 1)
    ax.set_xlabel(r"site $i$")
    ax.set_ylabel(rf"$\rho_{{{n1}}}(i, t)$")
    fig.legend(*ax.get_legend_handles_labels(), loc="outside right upper")
    base = {10: "TP10_kmc_rho30_t_N100_YYfig10.png", 11: "TP11_kmc_rho65_t_N100_YYfig11.png"}[fig_no]
    name = os.path.join(REF, f"YY_fig{fig_no}_check.png") if check else os.path.join(FIGS, base)
    fig.savefig(name)
    plt.close(fig)
    return name


def figure_TP10(check=False):
    return figure_rho(10, N1_PAIR[0], check)


def figure_TP11(check=False):
    return figure_rho(11, N1_PAIR[1], check)


def figure_TP12(check=False):
    plt = plt_setup()
    d = write_products()
    ref = T.read_ref("YY_fig12_digitized.csv") if check else {}
    fig, axs = plt.subplots(1, 2, figsize=(7.2, 3.0), layout="constrained")
    styles = {"end": "-", "static": "--"}
    for var, (ts, a) in d.items():
        for part, col, lab in ((0, 0.15, r"$n_1 < 50$"), (1, 0.6, r"$n_1 > 50$")):
            raw, floor = a[:, 3 * part], a[:, 3 * part + 1]
            axs[0].plot(ts, raw - floor, styles[var], lw=1.1, color=mpl_color(col),
                        label=f"{lab}, " + ("end of period" if var == "end" else "static run"))
        raw, floor = a[:, 6], a[:, 7]
        axs[1].plot(ts, raw - floor, styles[var], lw=1.1, color=mpl_color(0.35),
                    label="end of period" if var == "end" else "static run")
        if var == "end":
            axs[0].plot(ts, a[:, 1], ":", lw=0.7, color="0.5")
            axs[1].plot(ts, a[:, 7], ":", lw=0.7, color="0.5", label="noise floor")
    if check:
        for key, ax in (("n1<50", axs[0]), ("n1>50", axs[0]), ("inset all n1", axs[1])):
            r = ref[key]
            ax.plot(r[:, 0], r[:, 1], "o", ms=2.0, mfc="none", mec="0.45", mew=0.6)
    for k, ax in enumerate(axs):
        ax.set_xlim(0, 1500)
        ax.set_ylim(0, None)
        ax.set_xlabel(r"$t$")
        letter_above(ax, "ab"[k])
    axs[0].set_ylabel(r"$\delta_1(t)$ (floor subtracted)")
    fig.legend(*axs[0].get_legend_handles_labels(), loc="outside lower center", ncol=2, fontsize=7)
    name = os.path.join(REF, "YY_fig12_check.png") if check else os.path.join(FIGS, "TP12_kmc_delta1_t_N100_YYfig12.png")
    fig.savefig(name)
    plt.close(fig)
    return name


def figure_PP1(check=False):
    plt = plt_setup()
    outs = T.family_outs(FAM)
    ts = [t for t in L.STROBE]
    w, m1, m2 = [], [], []
    for t in ts:
        Ps = [T.sp(o)[next(j for j, v in T.sp(o).items() if abs(v[0] - t) < 1e-9)][1] for o in outs]
        P = np.mean(Ps, 0)
        n = np.arange(P.shape[0])
        w.append(L.leg_weight(P))
        m1.append(P.sum(1) @ n)
        m2.append(P.sum(0) @ n)
    fig, axs = plt.subplots(1, 2, figsize=(7.0, 2.8), layout="constrained")
    axs[0].plot(ts, w, "o-", ms=2.4, lw=0.9, color=mpl_color(0.3))
    axs[0].axhline(0.5, color="0.6", lw=0.6)
    axs[0].set_ylabel(r"leg weight $w(t)$ ($n_1 > n_2$)")
    axs[1].plot(ts, m1, "-", lw=1.1, color=mpl_color(0.15), label=r"$\langle n_1\rangle$")
    axs[1].plot(ts, m2, "--", lw=1.1, color=mpl_color(0.65), label=r"$\langle n_2\rangle$")
    axs[1].set_ylabel("particles")
    for k, ax in enumerate(axs):
        ax.set_xlim(0, 1500)
        ax.set_xlabel(r"$t$")
        letter_above(ax, "ab"[k])
    fig.legend(*axs[1].get_legend_handles_labels(), loc="outside right upper")
    name = os.path.join(FIGS, "PP1_kmc_leg_weight_t_N100.png")
    fig.savefig(name)
    plt.close(fig)
    return name, (min(w), ts[int(np.argmin(w))], w[0])


# =============================================================================
# Captions (numbers from the data; test P18)
# =============================================================================

def peaks(ts, y):
    """Time and height of the maximum of y(t)."""
    k = int(np.argmax(y))
    return ts[k], y[k]


def captions():
    outs = T.family_outs(FAM)
    d = delta_curves()
    lines = []
    f9 = T.read_ref("YY_fig9_digitized.csv")
    r9 = []
    for t in T_FIG:
        m, e = T.pooled_leg(outs, t)
        r9.append(f"t = {tlabel(t)}: rms {T.rms_P(m, f9['t=' + tlabel(t).replace(' ', '')]):.5f}")
    ev = np.mean([L.stat(o, "events") for o in outs])
    lines.append("TP9_kmc_P_n1_t_N100_YYfig9.png: P(n1, t) on the leg n2 < n1 (normalised), N = 100, base rate "
                 f"B = {L.BASES[FAM]:g} (chosen by test P2 from Fig. 9), beta1 = 0.535 for 100 time units at the "
                 f"start of every period tau = 10 000; t from the start of the pulse, t = 10 000 = end of the "
                 f"period (strobe at t = 0); {len(outs)} seeds x {L.PR_PERIODS} periods ({ev:.2g} events per seed), "
                 f"warm-up {L.WARM} periods; bands = block errors. Against [YY] Fig. 9: " + "; ".join(r9)
                 + ". The other base 0.275 is in the report (P2).")
    for fig_no, n1 in ((10, N1_PAIR[0]), (11, N1_PAIR[1])):
        lines.append(f"TP{fig_no}_kmc_rho{n1 + 1}_t_N100_YYfig{fig_no}.png: conditioned profiles rho_{n1}(i, t) = "
                     f"<[tau_i = 1] | n1 = {n1}, n1 > n2> at the instants t = 120, 300, 1500, 10 000; [YY]'s label "
                     f"{n1 + 1} read as n1 - 1 = {n1} (their curves sum to {n1}, as Fig. 2 in stage 8); "
                     "instantaneous samples, not time-weighted; bands = block errors.")
    a_end, a_st = d["end"][1], d["static"][1]
    f12 = T.read_ref("YY_fig12_digitized.csv")
    rms = {}
    for var, (tsv, av) in d.items():
        rms[var] = [float(np.sqrt(np.mean((np.interp(f12[key][:, 0], tsv, av[:, 3 * k] - av[:, 3 * k + 1])
                                           - f12[key][:, 1]) ** 2)))
                    for k, key in ((0, "n1<50"), (1, "n1>50"), (2, "inset all n1"))]
    best = "static run (stage-8 R2)" if sum(rms["static"]) < sum(rms["end"]) else "end-of-period strobe"
    ts = d["end"][0]
    pk = {nm: peaks(ts, a_end[:, 3 * p] - a_end[:, 3 * p + 1]) for p, nm in ((0, "below"), (1, "above"))}
    pk["all"] = peaks(ts, a_end[:, 6] - a_end[:, 7])
    pks = {nm: peaks(ts, a_st[:, 3 * p] - a_st[:, 3 * p + 1]) for p, nm in ((0, "below"), (1, "above"))}
    pks["all"] = peaks(ts, a_st[:, 6] - a_st[:, 7])
    lines.append("TP12_kmc_delta1_t_N100_YYfig12.png: delta1(t) = sum_n1 [P(n1, t) - P(n1, inf)]^2 ([YY] Eq. 2), "
                 "floor-subtracted (noise floor sum [Var P(n1, t) + Var P(n1, inf)] as a thin dotted line); (a) "
                 "n1 < 50 and n1 > 50 (n1 = 50 in neither), (b) all n1 (instead of [YY]'s inset). Solid: P(n1, "
                 "inf) from the end-of-period strobe; dashed: from the static run at B (stage-8 R2). Peaks (end "
                 "of period): " + ", ".join(f"{k} t = {v[0]:g} ({v[1]:.2e})" for k, v in pk.items())
                 + "; (static): " + ", ".join(f"{k} t = {v[0]:g} ({v[1]:.2e})" for k, v in pks.items())
                 + ". [YY] (read): n1 > 50 at t ~ 260 (0.00251), n1 < 50 at t ~ 360 (0.00154), all at t ~ 300 "
                 f"(0.00388). rms against the digitised [YY] curves (n1 < 50, n1 > 50, all): end of period "
                 f"{', '.join(f'{x:.1e}' for x in rms['end'])}; static run {', '.join(f'{x:.1e}' for x in rms['static'])}"
                 f": [YY]'s Fig. 12 is reproduced with P(n1, inf) from the {best}.")
    name, (wmin, tmin, w0) = figure_PP1()
    lines.append(f"PP1_kmc_leg_weight_t_N100.png: (a) weight of the leg n1 > n2 after the pulse, w(0) = {w0:.3f} "
                 f"(end of the previous period), minimum {wmin:.3f} at t = {tmin:g}; grey: the symmetric 0.5; (b) "
                 "<n1>(t), <n2>(t) from the same strobe histograms; N = 100, B = 0.2675.")
    return lines


def write_captions():
    lines = captions()
    with open(CAPTIONS, "w", newline="\n") as f:
        f.write("\n".join(lines) + "\n")
    return lines


FIGURES = {"TP9": figure_TP9, "TP10": figure_TP10, "TP11": figure_TP11, "TP12": figure_TP12}


def main(argv):
    L.NO_RUN = True
    os.makedirs(FIGS, exist_ok=True)
    if "--captions" in argv:
        write_captions()
        return 0
    for k in [a for a in argv if a in FIGURES] or list(FIGURES):
        for chk in (False, True):
            print("wrote", FIGURES[k](check=chk))
    print("wrote", figure_PP1()[0])
    write_captions()
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
