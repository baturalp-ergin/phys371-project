"""fig_driven.py - figures of stage 9 (two species, large N, periodic drive): the reproductions
of [YY] Figs. 3-8 (TD3-TD8) with their check figures, the physics figure PD2 and the
verification figures VD1-VD3.

Specification: DRIVEN_FIGURES.md (standard section 0, TD3-TD8, PD1-PD2, VD1-VD3, captions file)
and DRIVEN_2SPECIES.md (families DR1-DR8 Part C, references Part D, tests Part E).

  python fig_driven.py TD4 TD7     only these figures (and their products and captions)
  python fig_driven.py             every figure whose run files are present
  python fig_driven.py --captions  only data/fig_summary_driven.txt (test D32: regenerate, diff)

Reads the run files in data/ (never starts tasep2) and writes figures/<name>.png,
Ref Figures/YY_fig<k>_check.png, the pooled products data/TD*.csv and
data/fig_summary_driven.txt. Every number in a caption is computed here from the data (no
hand-typed numbers, D32). The functions between "BEGIN COPY" and "END COPY" are verbatim copies
of stage-8 code (Part G; test D4). Run with the python.org install (py -3.12).
"""

import csv
import json
import math
import os
import sys

import numpy as np

import driven as L

VERSION = "1.0"
FIGS = os.path.join(L.HERE, "figures")
REF = os.path.join(L.HERE, "Ref Figures")
CAPTIONS = os.path.join(L.DATA, "fig_summary_driven.txt")
SMOOTH = 1.5                     # outline selection on p smoothed by 1.5 cells (as stage 8, D.2)
LEVELS = (0.75, 0.25)            # HPD masses (as [YY] Fig. 1; Fig. 3 does not state its levels)
N200 = 200
STATIC_0275 = os.path.join(L.STAGE8, "data")      # stage-8 R1 at beta = 0.275 (tau -> 0 limit)


# =============================================================================
# Copied verbatim from stage 8 (Part G; test D4; csv_header dropped, correction 2026-11-30)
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


# BEGIN COPY from "8) Two Species Large N/fig_largeN.py" v1.1, function outline; do not edit here
def outline(ax, mask, ls, lw=1.0, halo=True, color="k"):
    from matplotlib import patheffects as pe
    N = mask.shape[0] - 1
    n = np.arange(N + 1)
    cs = ax.contour(n, n, mask.T.astype(float), [0.5], colors=color, linestyles=ls, linewidths=lw)
    if halo:
        cs.set(path_effects=[pe.withStroke(linewidth=lw + 1.8, foreground="w"), pe.Normal()])
# END COPY


# BEGIN COPY from "8) Two Species Large N/fig_largeN.py" v1.1, function square_axes; do not edit here
def square_axes(ax, N, left, bottom):
    ax.set_xlim(0, N)
    ax.set_ylim(0, N)
    ax.set_aspect("equal")
    ax.set_xticks([0, N // 2, N])
    ax.set_yticks([0, N // 2, N])
    ax.tick_params(labelbottom=bottom, labelleft=left)
    if bottom:
        ax.set_xlabel(r"$n_1$ (particles)")
    if left:
        ax.set_ylabel(r"$n_2$ (particles)")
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


# BEGIN COPY from "8) Two Species Large N/fig_largeN.py" v1.1, function hpd; do not edit here
def hpd(p, mass):
    mask, m = L.hpd_region(p, mass, smooth=SMOOTH)
    return {"mask": mask, "mass": m, "comps": L.components(mask)}
# END COPY


# BEGIN COPY from "8) Two Species Large N/fig_largeN.py" v1.1, function mpl_color; do not edit here
def mpl_color(v):
    import matplotlib
    return matplotlib.colormaps["viridis"](v)
# END COPY


# =============================================================================
# Products: header and readers (new code)
# =============================================================================

def product_header(f, name, outs, extra=()):
    """Header of a pooled product (user, 2026-11-30): product name, N, all rates and the drive
    schedule, periods and warm-up periods per seed, seeds and inits, strobe times where used,
    the pooled run files, and the driven.py / fig_driven.py versions."""
    o = outs[0]
    h = o["header"]
    f.write(f"# {name}\n# written by fig_driven.py {VERSION} (driven.py {L.VERSION})\n")
    Ns = sorted({int(L.hval(x, "N")) for x in outs})
    f.write(f"# N = {', '.join(map(str, Ns))}; alpha1 = {h['alpha1']}, alpha2 = {h['alpha2']}, "
            f"delta = {h['delta']}, gamma1 = {h['gamma1']}, gamma2 = {h['gamma2']}\n")
    if "beta0" in h:
        dbs = sorted({L.hval(x, "dbeta") for x in outs})
        taus = sorted({L.hval(x, "tau") for x in outs})
        f.write(f"# drive: square wave beta1 = beta0 - dbeta s(t), beta2 = beta0 + dbeta s(t); "
                f"beta0 = {L.hval(o, 'beta0'):g}; dbeta = {', '.join(f'{d:g}' for d in dbs)}; "
                f"{len(taus)} periods tau from {taus[0]:g} to {taus[-1]:g} (per row below)\n")
    elif "schedule (d:beta1:beta2)" in h:
        f.write(f"# drive: --schedule tau = {h['tau']}, pieces {h['schedule (d:beta1:beta2)']}\n")
    else:
        f.write(f"# static rates beta1 = {h['beta1']}, beta2 = {h['beta2']}\n")
    if "periods" in h:
        pw = sorted({(int(L.hval(x, "periods")), int(L.hval(x, "warm_periods"))) for x in outs})
        f.write("# periods and warm-up periods per seed: "
                + ("; ".join(f"{p}/{w}" for p, w in pw) if len(pw) <= 6 else
                   f"{len(pw)} combinations, Part C rule (>= 2000 periods and >= 2e6 N/200 time "
                   f"units; warm-up >= 20 periods and >= 5e4 time units); per row below") + "\n")
    seeds = [h2["header"]["seed"].split()[0] for h2 in outs]
    inits = [h2["header"]["init"].split()[0] for h2 in outs]
    f.write(f"# seeds {seeds[0]}..{seeds[-1]} ({len(seeds)} runs); inits "
            + ", ".join(f"{k} {inits.count(k)}" for k in sorted(set(inits))) + "\n")
    st = sorted({x["header"].get("strobe_times", "").split(" ")[0] for x in outs} - {""})
    if st:
        f.write(f"# strobe times: {'; '.join(st)}\n")
    for line in extra:
        f.write(f"# {line}\n")
    f.write("# pooled run files: " + ", ".join(os.path.basename(x["path"]) for x in outs) + "\n")


def all_outs(runs):
    return [o for v in L.points(runs).values() for o in v]


def write_rows(path, name, outs, cols, rows, extra=()):
    os.makedirs(L.DATA, exist_ok=True)
    with open(path, "w", newline="\n") as f:
        product_header(f, name, outs, extra)
        w = csv.writer(f, lineterminator="\n")
        w.writerow(cols)
        for r in rows:
            w.writerow([f"{x:.10g}" if isinstance(x, float) else x for x in r])


def read_ref(name):
    """Digitised [YY] data: {curve label: array (x, y)}."""
    res = {}
    with open(os.path.join(REF, name)) as f:
        for s in f:
            if s.startswith("#"):
                continue
            k, x, y = s.strip().split(",")
            try:
                res.setdefault(k, []).append((float(x), float(y)))
            except ValueError:
                continue                       # the column-name line
    return {k: np.array(v) for k, v in res.items()}


def static_spread_0275():
    """tau -> 0 limit: sqrt(Var n1 + Var n2) at beta = 0.275, N = 200, stage-8 R1 (5 seeds,
    read in place): mean and seed-scatter error."""
    import glob
    v = []
    for p in sorted(glob.glob(os.path.join(STATIC_0275, "R1_N200_b0.275_s8000[1][0-4]*.csv"))):
        P = L.p_matrix(L.out_of(p))[0]
        n = np.arange(P.shape[0])
        a, b = P.sum(1), P.sum(0)
        v.append(math.sqrt(a @ n ** 2 - (a @ n) ** 2 + b @ n ** 2 - (b @ n) ** 2))
    return float(np.mean(v)), float(np.std(v, ddof=1) / math.sqrt(len(v))), len(v)


def static_spread_dr7(b1):
    v = []
    for r in L.dr7_runs():
        if r.b1 == b1 and os.path.exists(r.path):
            P = L.p_matrix(L.out_of(r.path))[0]
            n = np.arange(P.shape[0])
            a, b = P.sum(1), P.sum(0)
            v.append(math.sqrt(a @ n ** 2 - (a @ n) ** 2 + b @ n ** 2 - (b @ n) ** 2))
    return float(np.mean(v)), float(np.std(v, ddof=1) / math.sqrt(len(v))), len(v)


# =============================================================================
# TD4 / TD5 / TD8 data (spread and area against tau)
# =============================================================================

COLS = ["N", "dbeta", "tau", "tau_over_N", "seeds", "periods", "warm_periods", "events_per_seed",
        "spread", "spread_err_blocks", "spread_err_seeds", "A_one_lobe", "A_err_blocks",
        "A_err_seeds", "A_over_N2", "A_over_N2_err"]


def row_values(r):
    eA = L.err_tot(r, "A")
    return [r["N"], r["dbeta"], r["tau"], r["tau"] / r["N"], r["seeds"], r["periods"], r["warm"],
            r["events"], r["spread"], r["spread_err_b"], r["spread_err_s"], r["A"], r["A_err_b"],
            r["A_err_s"], r["A"] / r["N"] ** 2, eA / r["N"] ** 2]


def table_of(families):
    runs = [r for f in families for r in L.FAMILIES[f]()]
    return L.spread_table(runs), all_outs(runs)


def data_TD4():
    rows, outs = table_of(["DR5", "DR1"])
    s0, e0, n0 = static_spread_0275()
    sinf, einf, ninf = static_spread_dr7(0.175)
    write_rows(os.path.join(L.DATA, "TD4_spread_N200_db0.1.csv"),
               "TD4: Delta-bar(tau), N = 200, dbeta = 0.1 (DR5 for tau < 20, DR1); stroboscopic; "
               "errors: blocks = jackknife over blocks of whole periods combined over seeds, "
               "seeds = scatter of the per-seed values", outs, COLS, [row_values(r) for r in rows],
               extra=(f"limit tau -> 0 (static beta = 0.275, stage-8 R1, {n0} seeds) = {s0!r} +- {e0!r}",
                      f"limit tau -> infinity (static (0.175, 0.375), DR7, {ninf} seeds) = {sinf!r} +- {einf!r}"))
    return rows


def data_TD5():
    rows, outs = table_of(["DR1", "DR2"])
    write_rows(os.path.join(L.DATA, "TD5_spread_N200.csv"),
               "TD5: Delta-bar(tau), N = 200, dbeta = 0.05 (DR2) and 0.1 (DR1)", outs, COLS,
               [row_values(r) for r in rows])
    return rows


def data_TD8():
    rows, outs = table_of(["DR1", "DR2"])
    write_rows(os.path.join(L.DATA, "TD8_area_N200.csv"),
               "TD8: one-lobe hysteresis area |A| = (|A1| + |A2|)/2 (project rules section 2, lobes "
               "split at the diagonal crossings), N = 200; both lobes = 2 |A|", outs, COLS,
               [row_values(r) for r in rows])
    return rows


def data_TD7():
    pts = L.points(L.dr1_runs())
    out, outs = [], []
    for tau in L.FIG7_TAUS:
        v = pts[(N200, 0.1, float(tau))]
        outs += v
        m1, e1, m2, e2 = L.loop(v)
        for i in range(len(m1)):
            out.append([float(tau), i, tau * i / L.K_PHASE, m1[i], e1[i], m2[i], e2[i]])
    write_rows(os.path.join(L.DATA, "TD7_loops_N200.csv"),
               "TD7: stroboscopic loops <n1>(t_i), <n2>(t_i), t_i = i tau/100, N = 200, dbeta = 0.1 "
               "(DR1, mean of the seeds)", outs,
               ["tau", "i", "t", "n1", "n1_err", "n2", "n2_err"], out)
    return out


def data_TD3():
    pts = L.points(L.dr4_runs())
    rows, outs, res = [], [], {}
    for (N, db, tau), v in pts.items():
        outs += v
        S = L.pooled_strobe(v)
        for j, (t, P, E) in S.items():
            masks = [hpd(P, m) for m in LEVELS]
            res[(tau, j)] = (t, P, masks)
            for a, b in zip(*np.nonzero(P)):
                rows.append([tau, j, t, int(a), int(b), P[a, b], E[a, b],
                             int(masks[0]["mask"][a, b]), int(masks[1]["mask"][a, b])])
    write_rows(os.path.join(L.DATA, "TD3_strobe_p_N200.csv"),
               "TD3: stroboscopic p(n1, n2, t_j), t_j = 0, tau/4, tau/2, 3tau/4, N = 200, dbeta = 0.1 "
               "(DR4, mean of the seeds); in75 / in25 = cell of the 75 % / 25 % highest-probability "
               "region (outline selection on p smoothed by 1.5 cells)", outs,
               ["tau", "j", "t", "n1", "n2", "P", "error", "in75", "in25"], rows)
    return res


# =============================================================================
# Figures
# =============================================================================

def band(ax, x, y, e, color, marker, label, ms=2.6, ls="none"):
    ax.fill_between(x, y - e, y + e, color=color, alpha=0.25, lw=0)
    ax.plot(x, y, marker=marker, ms=ms, ls=ls, lw=0.8, color=color, mfc=color, mec=color,
            label=label)


def letters_top(ax, taus, labels):
    top = ax.secondary_xaxis("top")
    top.set_xticks(taus)
    top.set_xticklabels(labels)
    top.tick_params(direction="in", length=3)
    lab = top.get_xticklabels()
    for k in range(len(lab) - 1):                 # neighbours closer than 3 % of the axis
        lo, hi = ax.get_xlim()
        if (taus[k + 1] - taus[k]) / (hi - lo) < 0.03:
            lab[k].set_ha("right")
    ax.tick_params(top=False, which="both")


def figure_TD4(check=False):
    plt = plt_setup()
    rows = data_TD4()
    s0, e0, n0 = static_spread_0275()
    sinf, einf, ninf = static_spread_dr7(0.175)
    tau = np.array([r["tau"] for r in rows])
    y = np.array([r["spread"] for r in rows])
    e = np.array([L.err_tot(r) for r in rows])
    ref = read_ref("YY_fig4_digitized.csv") if check else {}
    fig, axs = plt.subplots(1, 2, figsize=(7.0, 3.2 if check else 2.9), layout="constrained")
    c = mpl_color(0.25)
    for k, (ax, lo, hi) in enumerate(((axs[0], 0, 2000), (axs[1], 2000, 10000))):
        sel = (tau >= lo) & (tau <= hi)
        band(ax, tau[sel], y[sel], e[sel], c, "o", "KMC")
        if check:
            r = ref["main" if k == 0 else "inset"]
            ax.plot(r[:, 0], r[:, 1], ls="--", lw=0.9, color="0.45", label="[YY] Fig. 4")
        ax.set_xlim(lo, hi)
        ax.set_xlabel(r"$\tau$")
        if k == 0:
            ax.hlines(s0, lo, lo + 150, colors="0.2", linestyles=":", lw=1.0)
            letters_top(ax, [L.LETTERS[x] for x in "ABCD"], list("ABCD"))
            ax.set_ylabel(r"$\bar\Delta$ (particles)")
        else:
            ax.hlines(sinf, hi - 1200, hi, colors="0.2", linestyles=":", lw=1.0)
            letters_top(ax, [L.LETTERS["E"]], ["E"])
        letter(ax, "ab"[k], dx=-0.03)
    axs[0].set_ylim(0, 75)
    axs[1].set_ylim(0, max(30.0, float(np.max(y[tau >= 2000] + e[tau >= 2000])) * 1.15))
    if check:
        fig.legend(*axs[0].get_legend_handles_labels(), loc="outside lower center", ncol=2)
    name = os.path.join(REF, "YY_fig4_check.png") if check else os.path.join(FIGS, "TD4_kmc_spread_vs_tau_N200_YYfig4.png")
    fig.savefig(name)
    plt.close(fig)
    return name


def figure_TD5(check=False):
    plt = plt_setup()
    rows = data_TD5()
    fig, ax = plt.subplots(figsize=(5.6 if check else 5.2, 3.0), layout="constrained")
    ref = read_ref("YY_fig5_digitized.csv") if check else {}
    for k, (db, mk) in enumerate(((0.05, "o"), (0.1, "s"))):
        rr = [r for r in rows if abs(r["dbeta"] - db) < 1e-12 and r["tau"] <= 3500]
        band(ax, np.array([r["tau"] for r in rr]), np.array([r["spread"] for r in rr]),
             np.array([L.err_tot(r) for r in rr]), mpl_color(0.15 + 0.55 * k), mk,
             rf"$\Delta\beta = {db:g}$", ms=2.3)
        if check:
            r = ref[f"dbeta={db:g}"]
            ax.plot(r[:, 0], r[:, 1], ls="--" if k else ":", lw=0.9, color="0.45",
                    label=rf"[YY] $\Delta\beta = {db:g}$")
    ax.set_xlim(0, 3500)
    ax.set_ylim(0, 75)
    ax.set_xlabel(r"$\tau$")
    ax.set_ylabel(r"$\bar\Delta$ (particles)")
    fig.legend(*ax.get_legend_handles_labels(), loc="outside right upper")      # outside the frame
    name = os.path.join(REF, "YY_fig5_check.png") if check else os.path.join(FIGS, "TD5_kmc_spread_vs_tau_dbeta_N200_YYfig5.png")
    fig.savefig(name)
    plt.close(fig)
    return name


def figure_TD7(check=False):
    plt = plt_setup()
    rows = np.array(data_TD7(), float)
    fig, ax = plt.subplots(figsize=(4.8, 3.6), layout="constrained")
    ax.plot([0, 180], [0, 180], color="0.6", lw=0.6)
    ref = read_ref("YY_fig7_digitized.csv") if check else {}
    styles = ["-", "--", "-.", ":", "-", "--"]
    for k, tau in enumerate(L.FIG7_TAUS):
        d = rows[rows[:, 0] == tau]
        c = mpl_color(0.9 * k / (len(L.FIG7_TAUS) - 1))
        x, y = np.append(d[:, 3], d[0, 3]), np.append(d[:, 5], d[0, 5])
        ax.plot(x, y, ls=styles[k], lw=1.1, color=c, label=rf"$\tau = {tau}$")
        ax.plot(d[::10, 3], d[::10, 5], "o", ms=2.2, color=c)
        ax.plot(d[0, 3], d[0, 5], "o", ms=5, mfc="none", mec=c, mew=1.0)
        if check:
            r = ref.get(f"tau={tau}")
            if r is not None:
                ax.plot(r[:, 0], r[:, 1], ls="--", lw=0.8, color="0.45")
    ax.set_xlim(0, 180)
    ax.set_ylim(0, 180)
    ax.set_xticks(range(0, 181, 30))
    ax.set_yticks(range(0, 181, 30))
    ax.set_aspect("equal")
    ax.set_xlabel(r"$\langle n_1\rangle$ (particles)")
    ax.set_ylabel(r"$\langle n_2\rangle$ (particles)")
    fig.legend(*ax.get_legend_handles_labels(), loc="outside right upper", handlelength=2.6)
    name = os.path.join(REF, "YY_fig7_check.png") if check else os.path.join(FIGS, "TD7_kmc_loops_N200_YYfig7.png")
    fig.savefig(name, bbox_inches="tight", pad_inches=0.03)   # equal aspect + outside legend
    plt.close(fig)
    return name


def figure_TD8(check=False):
    plt = plt_setup()
    rows = data_TD8()
    ref = read_ref("YY_fig8_digitized.csv") if check else {}
    fig, axs = plt.subplots(1, 2, figsize=(7.0, 3.2), layout="constrained")
    for p, (ax, hi) in enumerate(((axs[0], 50), (axs[1], 8))):
        for k, (db, mk) in enumerate(((0.05, "o"), (0.1, "s"))):
            rr = [r for r in rows if abs(r["dbeta"] - db) < 1e-12]
            x = np.array([r["tau"] / r["N"] for r in rr])
            a = np.array([r["A"] / r["N"] ** 2 for r in rr])
            e = np.array([L.err_tot(r, "A") / r["N"] ** 2 for r in rr])
            if check and p == 1:              # check panel (b): both lobes = 2 |A|
                a, e = 2 * a, 2 * e
            sel = x <= (50 if check else hi)       # check: both panels over the full range
            band(ax, x[sel], a[sel], e[sel], mpl_color(0.15 + 0.55 * k), mk,
                 rf"$\Delta\beta = {db:g}$", ms=2.0)
            if check:
                r = ref[f"dbeta={db:g}"]
                ri = ref[f"inset dbeta={db:g}"]
                rr_ = np.vstack([r, ri])
                rr_ = rr_[np.argsort(rr_[:, 0])]
                ax.plot(rr_[:, 0], rr_[:, 1], ls="--" if k else ":", lw=0.9, color="0.45",
                        label=rf"[YY] $\Delta\beta = {db:g}$")
        ax.set_xlim(0, 50 if check else hi)
        ax.set_xlabel(r"$\tau/N$")
        letter_above(ax, "ab"[p])
    axs[0].set_ylabel(r"$|A_1|/N^2$ (one lobe)")
    if check:
        axs[1].set_ylabel(r"$2|A_1|/N^2$ (both lobes)")
    fig.legend(*axs[0].get_legend_handles_labels(), loc="outside lower center", ncol=4)
    name = os.path.join(REF, "YY_fig8_check.png") if check else os.path.join(FIGS, "TD8_kmc_area_vs_tau_N200_YYfig8.png")
    fig.savefig(name)
    plt.close(fig)
    return name


COL_T = ["0", r"\tau/4", r"\tau/2", r"3\tau/4"]


def figure_TD3(check=False):
    plt = plt_setup()
    res = data_TD3()
    taus = sorted({k[0] for k in res})
    ref = json.load(open(os.path.join(REF, "YY_fig3_contours_digitized.json"))) if check else None
    fig, axs = plt.subplots(len(taus), 4, figsize=(6.2, 1.55 * len(taus) + 0.5),
                            constrained_layout=True)
    for r, tau in enumerate(taus):
        for j in range(4):
            ax = axs[r, j]
            square_axes(ax, N200, j == 0, r == len(taus) - 1)
            t, P, masks = res[(tau, j)]
            _, _, masks_next = res[(tau, (j + 1) % 4)]
            dark, light = ("k", "0.0") if check else (mpl_color(0.15), mpl_color(0.65))
            for lev, m in enumerate(masks):
                outline(ax, m["mask"], "-", lw=1.0 if lev == 0 else 0.8, halo=False, color=dark)
            if not check:
                for lev, m in enumerate(masks_next):
                    outline(ax, m["mask"], "--", lw=0.8, halo=False, color=light)
            else:
                for pnl in ref["panels"]:
                    if pnl["tau"] == tau and pnl["t"] == ["0", "tau/4", "tau/2", "3tau/4"][j]:
                        for path in pnl["paths"]:
                            q = np.array(path["pts"])
                            ax.plot(q[:, 0], q[:, 1], color="0.55",
                                    ls="-" if path["when"] == "t" else "--", lw=0.7)
            if j == 0:
                ax.text(-0.62, 0.5, rf"$\tau = {tau:g}$", transform=ax.transAxes, rotation=90,
                        ha="center", va="center", fontsize=9)
            if r == len(taus) - 1:                 # t of the column below it
                ax.set_xlabel(r"$n_1$ (particles)" + "\n" + rf"$t = {COL_T[j]}$")
    name = os.path.join(REF, "YY_fig3_check.png") if check else os.path.join(FIGS, "TD3_kmc_strobe_p_N200_YYfig3.png")
    fig.savefig(name)
    plt.close(fig)
    return name


# =============================================================================
# Captions (every number from the data; test D32)
# =============================================================================

def letter_table(rows):
    """D23: positions and values of A (min), B (max), C (global min), D (global max)."""
    tau = np.array([r["tau"] for r in rows])
    y = np.array([r["spread"] for r in rows])
    e = np.array([L.err_tot(r) for r in rows])
    kinds = {"A": "min", "B": "max", "C": "min", "D": "max"}
    windows = {"A": 40.0, "B": 40.0, "C": 80.0, "D": 150.0}
    return {k: L.extremum(tau, y, e, L.LETTERS[k], kinds[k], windows[k]) for k in kinds}


def captions():
    lines = []
    rows4 = [r for r in data_TD4()]
    s0, e0, n0 = static_spread_0275()
    sinf, einf, _ = static_spread_dr7(0.175)
    lt = letter_table([r for r in rows4 if r["tau"] >= 20])
    lines.append("TD4_kmc_spread_vs_tau_N200_YYfig4.png: spread Delta-bar against the drive period "
                 f"tau, N = 200, beta0 = 0.275, dbeta = 0.1; {len(rows4)} tau points, 2 seeds each "
                 "(empty, all1); per point >= 2000 periods and >= 2e6 time units after >= 20 periods "
                 "and >= 5e4 time units of warm-up; stroboscopic estimator (t_i = i tau/100); bands "
                 "= the larger of the block (jackknife) and seed-scatter errors. Letters (parabola "
                 "through 5 points, bootstrap): " + "; ".join(
                     f"{k} tau = {v[0]:.0f} +- {v[1]:.0f}, Delta-bar = {v[2]:.1f} +- {v[3]:.1f}"
                     for k, v in lt.items())
                 + f". Dotted: tau -> 0 limit, static spread at beta = 0.275 ({s0:.2f} +- {e0:.2f}, "
                 f"stage 8, {n0} seeds); tau -> infinity limit, static (0.175, 0.375) "
                 f"({sinf:.2f} +- {einf:.2f}).")
    rows5 = data_TD5()
    l5 = {db: letter_table([r for r in rows5 if abs(r["dbeta"] - db) < 1e-12 and r["tau"] >= 20])
          for db in (0.05, 0.1)}
    lines.append("TD5_kmc_spread_vs_tau_dbeta_N200_YYfig5.png: Delta-bar(tau) for dbeta = 0.05 (circles) "
                 "and 0.1 (squares), N = 200, beta0 = 0.275, run lengths as TD4. Extrema (D25), dbeta = "
                 "0.05 vs 0.1: " + "; ".join(
                     f"{k} {l5[0.05][k][0]:.0f} +- {l5[0.05][k][1]:.0f} vs {l5[0.1][k][0]:.0f} +- "
                     f"{l5[0.1][k][1]:.0f}" for k in "ABCD") + ".")
    pts = L.points(L.dr1_runs())
    parts = []
    for tau in L.FIG7_TAUS:
        r = L.point_row(pts[(N200, 0.1, float(tau))])
        parts.append(f"tau = {tau}: |A| = {r['A']:.0f} +- {L.err_tot(r, 'A'):.0f}, crossings at "
                     + ", ".join(f"i = {c1}/{c2}" for c1, c2 in r["cross"]))
    lines.append("TD7_kmc_loops_N200_YYfig7.png: stroboscopic loops <n2>(t_i) against <n1>(t_i), "
                 "t_i = i tau/100, N = 200, dbeta = 0.1, mean of 2 seeds; markers every 10th phase, "
                 "open marker = t = 0 (the loop is travelled in the direction of increasing i); grey "
                 "line = diagonal. One-lobe areas (lobes split at the diagonal crossings): "
                 + "; ".join(parts) + ".")
    rows8 = data_TD8()
    ref = read_ref("YY_fig8_digitized.csv")
    d24 = []
    for db in (0.1, 0.05):
        rr = [r for r in rows8 if abs(r["dbeta"] - db) < 1e-12]
        x = np.array([r["tau"] / r["N"] for r in rr])
        a = np.array([r["A"] / r["N"] ** 2 for r in rr])
        g = np.isfinite(a)
        x, a = x[g], a[g]
        th = np.vstack([ref[f"dbeta={db:g}"], ref[f"inset dbeta={db:g}"]])
        th = th[(th[:, 0] >= x.min()) & (th[:, 0] <= x.max())]
        o = np.interp(th[:, 0], x, a)
        r1, r2 = np.sqrt(np.mean((o - th[:, 1]) ** 2)), np.sqrt(np.mean((2 * o - th[:, 1]) ** 2))
        k = int(np.argmax(a > 0.01))
        d24.append(f"dbeta = {db:g}: rms against [YY] {r1:.4f} (read as one lobe), {r2:.4f} (read as both "
                   f"lobes: {'matches' if r2 < r1 else 'does not match'}); "
                   f"saturation {np.mean(a[x > 40]):.4f} (one lobe); onset A/N^2 > 0.01 at tau/N = "
                   f"{x[k]:g} (N/tau = {1 / x[k]:.3f})")
    lines.append("TD8_kmc_area_vs_tau_N200_YYfig8.png: one-lobe hysteresis area |A|/N^2 = (|A1| + "
                 "|A2|)/(2 N^2) against tau/N, N = 200, beta0 = 0.275, (a) tau/N = 0-50, (b) zoom "
                 "0-8; bands = larger of block and seed errors. [YY]'s own Figs. 7 and 8 differ by a "
                 "factor 2.00 (their Fig. 8 = both lobes of their Fig. 7; DRIVEN_2SPECIES Part A). "
                 + "; ".join(d24) + ".")
    res = data_TD3()
    taus = sorted({k[0] for k in res})
    pts4 = L.points(L.dr4_runs())
    lines.append("TD3_kmc_strobe_p_N200_YYfig3.png: stroboscopic p(n1, n2, t) at t = 0, tau/4, tau/2, "
                 "3tau/4 (columns) for tau = " + ", ".join(f"{t:g}" for t in taus) + " (rows; letters "
                 "A-E of Fig. 4), N = 200, beta0 = 0.275, dbeta = 0.1; solid dark: regions of highest "
                 "probability holding 75 % and 25 % at t, dashed light: the same at t + tau/4 (as [YY]; "
                 "[YY] do not state their contour levels, 75 % / 25 % as their Fig. 1); outline "
                 "selection on p smoothed by 1.5 cells. Per row: " + "; ".join(
                     f"tau = {k[2]:g}: {len(v)} seeds x {int(L.hval(v[0], 'periods'))} periods "
                     f"({np.mean([L.stat(o, 'events') for o in v]):.2g} events per seed), warm-up "
                     f"{int(L.hval(v[0], 'warm_periods'))} periods" for k, v in pts4.items()) + ".")
    rows6 = data_TD6()
    ext = []
    for N in NS_TD6:
        mn, mx = scaled_extrema(rows6, N)
        ext.append(f"N = {N}: minimum tau/N = {mn[0]:.2f} +- {mn[1]:.2f} (Delta-bar/N = {mn[2]:.3f}), maximum "
                   f"{mx[0]:.2f} +- {mx[1]:.2f} ({mx[2]:.3f})")
    lines.append("TD6_kmc_spread_scaled_N50-400_YYfig6.png: Delta-bar/N against tau/N for N = 50, 100, 200, 300, "
                 "400 (DR3; N = 200 from DR1), dbeta = 0.1, tau/N = 0.125-10, 2 seeds per point, run lengths >= "
                 "2000 periods and >= 2e6 N/200 time units; bands = larger of block and seed errors. Extrema "
                 "(parabola through 5 points, bootstrap; D26): " + "; ".join(ext) + ".")
    name, speeds, ((rm, erm), (rp, erp)) = figure_PD2()
    lines.append("PD2_kmc_shock_position_vs_t_N200.png: (a) n1(t) over three periods at tau = 2000 and 5000 "
                 f"(DR8, sampled every {L.DR8_DT:g} time units over {L.DR8_PERIODS} periods per seed); (b) shock "
                 f"position x_s = (rho_+ N - n1)/(rho_+ - rho_-), N = 200, with the plateau densities rho_- = "
                 f"{rm:.4f}, rho_+ = {rp:.4f} measured in stage 8 (TL2), drawn only where 0 < x_s < N; (c) shock "
                 "speed during the switch, abs(slope) of a straight-line fit of x_s(t) between 30 % and 70 % of "
                 "each half-period's excursion inside the lattice: " + "; ".join(
                     f"tau = {t:g}: {v:.3f} +- {e:.3f} sites per unit time ({n} crossings)"
                     for t, (v, e, n) in speeds.items()) + "; the two differ by "
                 f"{abs(speeds[5000.0][0] - speeds[2000.0][0]) / math.hypot(speeds[5000.0][1], speeds[2000.0][1]):.1f} "
                 "sigma, so the speed depends on tau; grey dashed: [YY]'s 0.2.")
    lines.append("VD1_kmc_vs_exact_strobe_p_N6.png: stroboscopic P(n1, t) at t = 0, tau/4, tau/2, 3tau/4, N = 6, "
                 "tau = 30, dbeta = 0.1: KMC markers (DR6, 2e5 periods) on the exact Floquet lines "
                 "(floquet_schedule, stage 5); tests D6, D7.")
    _, zmax = figure_VD2()
    lines.append("VD2_kmc_vs_exact_pulse_schedule_N6.png: <n1>(t) over one period of the short pulse schedule "
                 "10:0.535:0.275, 110:0.275:0.275 (tau = 120, N = 6; grey band = the pulse): KMC (DR6, 1e5 "
                 f"periods, stroboscopic, bands = block errors) on the exact floquet_schedule line; max abs(z) "
                 f"over the 100 phases {zmax:.2f}; test D10.")
    d3 = vd3_data()
    nout = {db: sum(1 for t, F, lo, hi in v if not lo <= F <= hi) for db, v in d3.items()}
    lines.append("VD3_kmc_cp_identity_vs_tau_N200.png: F statistic of the CP test <n1>(t + tau/2) = <n2>(t) "
                 "(Hotelling T^2 on 10 phase groups, 40 blocks of the 2 seeds; D9) against tau, dbeta = 0.05 "
                 "and 0.1; grey line = upper 99.73 % limit of F; points above it are non-ergodic tau: "
                 + ", ".join(f"dbeta = {db:g}: {n} of {len(d3[db])}" for db, n in nout.items()) + ".")
    return lines


def write_captions():
    lines = captions()
    with open(CAPTIONS, "w", newline="\n") as f:
        f.write("\n".join(lines) + "\n")
    return lines


# =============================================================================
# STOP 4: TD6 (finite-size scaling), PD2 (shock speed), VD1-VD3 (verification)
# =============================================================================

NS_TD6 = (50, 100, 200, 300, 400)


def data_TD6():
    rows, outs = table_of(["DR3"])
    r200, o200 = table_of(["DR1"])
    rows += [r for r in r200 if r["tau"] / r["N"] <= 10 + 1e-9]
    outs += [o for o in o200 if L.hval(o, "tau") / 200 <= 10 + 1e-9]
    rows.sort(key=lambda r: (r["N"], r["tau"]))
    write_rows(os.path.join(L.DATA, "TD6_spread_scaled.csv"),
               "TD6: Delta-bar/N against tau/N, N = 50, 100, 300, 400 (DR3) and 200 (DR1, tau/N <= 10), "
               "dbeta = 0.1", outs, COLS, [row_values(r) for r in rows])
    return rows


def scaled_extrema(rows, N):
    """D26: minimum near tau/N = 1.5 and maximum near 3.0 of Delta-bar/N for one N."""
    rr = [r for r in rows if r["N"] == N and r["tau"] / N >= 0.2]
    x = np.array([r["tau"] / N for r in rr])
    y = np.array([r["spread"] / N for r in rr])
    e = np.array([L.err_tot(r) / N for r in rr])
    return (L.extremum(x, y, e, 1.5, "min", window=0.6), L.extremum(x, y, e, 3.0, "max", window=1.0))


def figure_TD6(check=False):
    plt = plt_setup()
    rows = data_TD6()
    ref = read_ref("YY_fig6_digitized.csv") if check else {}
    fig, ax = plt.subplots(figsize=(5.4, 3.0), layout="constrained")
    styles = ["-", "--", "-.", ":", (0, (5, 1))]
    for k, N in enumerate(NS_TD6):
        rr = [r for r in rows if r["N"] == N]
        x = np.array([r["tau"] / N for r in rr])
        y = np.array([r["spread"] / N for r in rr])
        e = np.array([L.err_tot(r) / N for r in rr])
        c = mpl_color(0.9 * k / (len(NS_TD6) - 1))
        ax.fill_between(x, y - e, y + e, color=c, alpha=0.25, lw=0)
        ax.plot(x, y, ls=styles[k], lw=1.1, color=c, label=rf"$N = {N}$")
        if check and f"N={N}" in ref:
            r = ref[f"N={N}"]
            ax.plot(r[:, 0], r[:, 1], "o", ms=2.2, mfc="none", mec="0.45", mew=0.6)
    ax.set_xlim(0, 10)
    ax.set_ylim(0, None)
    ax.set_xlabel(r"$\tau/N$")
    ax.set_ylabel(r"$\bar\Delta/N$")
    fig.legend(*ax.get_legend_handles_labels(), loc="outside right upper", handlelength=2.6)
    name = os.path.join(REF, "YY_fig6_check.png") if check else os.path.join(FIGS, "TD6_kmc_spread_scaled_N50-400_YYfig6.png")
    fig.savefig(name)
    plt.close(fig)
    return name


def tl2_plateaus():
    """Stage-8 plateau densities rho_-, rho_+ of the shock profiles (TL2 header, read in place)."""
    with open(os.path.join(L.STAGE8, "data", "TL2_cond_N100_b0.2675.csv")) as f:
        for s in f:
            if s.startswith("# rho_minus"):
                a, b = s[2:].split(", rho_plus")
                rm = a.split("=")[1].split("+-")
                rp = b.split("=")[1].split("(")[0].split("+-")
                return (float(rm[0]), float(rm[1])), (float(rp[0]), float(rp[1]))
    raise KeyError("rho_minus")


def x_shock(n1, N, rm, rp):
    """Domain wall between rho_- (left) and rho_+ (right) at x_s: n1 = rho_- x_s + rho_+ (N - x_s),
    so x_s = (rho_+ N - n1) / (rho_+ - rho_-) (review 2026-11-30: the N = 200 intercept; the
    plateau densities are the measured stage-8 ones). Valid only for 0 < x_s < N."""
    return (rp * N - n1) / (rp - rm)


def shock_speeds(o, rm, rp, lo=0.3, hi=0.7):
    """D30: in every half-period, the crossing between the two states: x_s(t) from n1(t)
    ([series]), only where 0 < x_s < N, the part between 30 % and 70 % of the half-period's
    excursion; speed = abs(slope) of a straight-line fit of x_s(t) (sites per unit time)."""
    t, n1, n2 = L.series(o)
    N, tau, t0 = int(L.hval(o, "N")), L.hval(o, "tau"), L.hval(o, "t_warm")
    xs = x_shock(n1, N, rm, rp)
    half = np.floor((t - t0) / (tau / 2)).astype(int)
    v = []
    for h in np.unique(half):
        m = (half == h) & (xs > 0) & (xs < N)
        x, y = t[m], xs[m]
        if len(x) < 20:
            continue
        a, b = np.min(y), np.max(y)
        if b - a < 0.2 * N:
            continue
        sel = (y >= a + lo * (b - a)) & (y <= a + hi * (b - a))
        idx = np.nonzero(sel)[0]
        cut = np.nonzero(np.diff(idx) > 5)[0]
        idx = idx[:cut[0] + 1] if len(cut) else idx      # the crossing, not later fluctuations
        if len(idx) < 5:
            continue
        v.append(abs(np.polyfit(x[idx], y[idx], 1)[0]))
    return np.array(v)


def figure_PD2():
    plt = plt_setup()
    (rm, erm), (rp, erp) = tl2_plateaus()
    pts = L.points(L.dr8_runs())
    fig, axs = plt.subplots(1, 3, figsize=(7.4, 2.7), layout="constrained",
                            gridspec_kw={"width_ratios": [1.4, 1.4, 1.0]})
    speeds = {}
    for k, ((N, db, tau), outs) in enumerate(pts.items()):
        c = mpl_color(0.2 + 0.5 * k)
        o = outs[0]
        t, n1, n2 = L.series(o)
        t0 = L.hval(o, "t_warm")
        m = t < t0 + 3 * tau
        axs[0].plot((t[m] - t0) / tau, n1[m], lw=0.6, color=c, label=rf"$\tau = {tau:g}$")
        xs = x_shock(n1[m], N, rm, rp)
        xs = np.where((xs > 0) & (xs < N), xs, np.nan)        # inside the lattice only
        axs[1].plot((t[m] - t0) / tau, xs, lw=0.6, color=c)
        v = np.concatenate([shock_speeds(x, rm, rp) for x in outs])
        speeds[tau] = (float(np.mean(v)), float(np.std(v, ddof=1) / math.sqrt(len(v))), len(v))
    tt = sorted(speeds)
    axs[2].plot(tt, [speeds[t][0] for t in tt], "o", ms=4, color=mpl_color(0.3))
    for t in tt:
        axs[2].fill_between([t - 300, t + 300], speeds[t][0] - speeds[t][1], speeds[t][0] + speeds[t][1],
                            color=mpl_color(0.3), alpha=0.25, lw=0)
    axs[2].axhline(0.2, color="0.45", ls="--", lw=0.9)
    axs[0].set_xlabel(r"$t/\tau$")
    axs[0].set_ylabel(r"$n_1$ (particles)")
    axs[1].set_xlabel(r"$t/\tau$")
    axs[1].set_ylabel(r"$x_s$ (sites)")
    axs[1].set_ylim(0, 200)
    axs[2].set_xlabel(r"$\tau$")
    axs[2].set_ylabel("shock speed\n(sites per unit time)")   # two lines: fits the panel height
    axs[2].set_xlim(0, 6000)
    axs[2].set_ylim(0, 0.4)
    for k, ax in enumerate(axs):
        letter_above(ax, "abc"[k])
    fig.legend(*axs[0].get_legend_handles_labels(), loc="outside lower center", ncol=2)
    name = os.path.join(FIGS, "PD2_kmc_shock_position_vs_t_N200.png")
    fig.savefig(name)
    plt.close(fig)
    return name, speeds, ((rm, erm), (rp, erp))


def figure_VD1():
    plt = plt_setup()
    r = [x for x in L.dr6_runs() if x.name.startswith("DR6_N6_db0.1_tau30_")][0]
    o = L.out_of(r.path)
    exact, F = L.exact_schedule(6, L.square_pieces(0.1, 30.0), L.strobe_quarters(30.0))
    S = L.strobe_p(o)
    fig, ax = plt.subplots(figsize=(5.2, 3.0), layout="constrained")
    n = np.arange(7)
    labels = ["0", r"\tau/4", r"\tau/2", r"3\tau/4"]
    for j, (t, P, E, C) in S.items():
        c = mpl_color(0.85 * j / 3)
        ax.plot(n, exact[j].sum(1), "-", lw=2.0, color=c, label=rf"$t = {labels[j]}$")
        ax.plot(n, P.sum(1), "o", ms=4, color=c, mec="w", mew=0.8)
    ax.set_xlabel(r"$n_1$ (particles)")
    ax.set_ylabel(r"$P(n_1, t)$")
    fig.legend(*ax.get_legend_handles_labels(), loc="outside right upper")
    name = os.path.join(FIGS, "VD1_kmc_vs_exact_strobe_p_N6.png")
    fig.savefig(name)
    plt.close(fig)
    return name


def figure_VD2():
    plt = plt_setup()
    r = [x for x in L.dr6_runs() if x.name.startswith("DR6_N6_pulse0.535_")][0]
    o = L.out_of(r.path)
    ph = L.phase(o)
    times = list(ph["t"])
    exact, F = L.exact_schedule(6, L.PULSE_N6, times)
    n1x = np.array([P.sum(1) @ np.arange(7) for P in exact])
    fig, ax = plt.subplots(figsize=(4.6, 3.0), layout="constrained")
    c = mpl_color(0.3)
    ax.plot(times, n1x, "-", lw=2.0, color=c, label="exact (floquet_schedule)")
    ax.fill_between(ph["t"], ph["n1"] - ph["n1_err"], ph["n1"] + ph["n1_err"], color=c, alpha=0.25, lw=0)
    ax.plot(ph["t"], ph["n1"], "o", ms=2.6, color=c, mec="w", mew=0.5, label="KMC")
    ax.axvspan(0, 10, color="0.9", lw=0)
    ax.set_xlim(0, 120)
    ax.set_xlabel(r"$t$")
    ax.set_ylabel(r"$\langle n_1\rangle(t)$ (particles)")
    fig.legend(*ax.get_legend_handles_labels(), loc="outside lower center", ncol=2)
    name = os.path.join(FIGS, "VD2_kmc_vs_exact_pulse_schedule_N6.png")
    fig.savefig(name)
    plt.close(fig)
    return name, float(np.max(np.abs(ph["n1"] - n1x) / ph["n1_err"]))


def vd3_data():
    import test_driven as T
    out = {}
    for fam, db in (("DR1", 0.1), ("DR2", 0.05)):
        for (N, d, tau), outs in L.points(L.FAMILIES[fam]()).items():
            X = np.vstack([T.cp_blocks(o) for o in outs])
            F, pv, (lo, hi), z = T.hotelling(X, np.zeros(X.shape[1]))
            out.setdefault(db, []).append((tau, F, lo, hi))
    return out


def figure_VD3():
    plt = plt_setup()
    d = vd3_data()
    fig, ax = plt.subplots(figsize=(5.4, 3.0), layout="constrained")
    for k, (db, mk) in enumerate(((0.05, "o"), (0.1, "s"))):
        a = np.array(d[db])
        ax.plot(a[:, 0], a[:, 1], mk, ms=2.6, color=mpl_color(0.15 + 0.55 * k), label=rf"$\Delta\beta = {db:g}$")
        ax.plot(a[:, 0], a[:, 3], "-", lw=0.6, color="0.5")
    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.set_xlabel(r"$\tau$")
    ax.set_ylabel(r"$F$ of the CP test (T$^2$)")
    fig.legend(*ax.get_legend_handles_labels(), loc="outside right upper")
    name = os.path.join(FIGS, "VD3_kmc_cp_identity_vs_tau_N200.png")
    fig.savefig(name)
    plt.close(fig)
    return name


FIGURES = {"TD3": figure_TD3, "TD4": figure_TD4, "TD5": figure_TD5, "TD7": figure_TD7,
           "TD8": figure_TD8, "TD6": figure_TD6}
SINGLE = {"PD2": figure_PD2, "VD1": figure_VD1, "VD2": figure_VD2, "VD3": figure_VD3}


def main(argv):
    L.NO_RUN = True
    os.makedirs(FIGS, exist_ok=True)
    if "--captions" in argv:
        write_captions()
        return 0
    chosen = [a for a in argv if a in FIGURES or a in SINGLE] or list(FIGURES) + list(SINGLE)
    for k in chosen:
        if k in FIGURES:
            for chk in (False, True):
                print("wrote", FIGURES[k](check=chk))
        else:
            r = SINGLE[k]()
            print("wrote", r[0] if isinstance(r, tuple) else r)
    write_captions()
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
