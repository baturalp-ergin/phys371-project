"""fig_mutaco.py - stage 23 figures MU1, MU2 (MUTACO_2SPECIES.md §F), MU3, MU4 (§H); PNG 300 dpi in figures/,
captions written from the data into data/captions.md. Light seed bands (±1 sem), no error-bar lines,
no text inside the plot areas (legends below the axes).
Usage: ..\\.venv_mutaco\\Scripts\\python fig_mutaco.py
--report: only MU2 at print size -> figures/report/mutaco.png.
"""
import json
import sys
from pathlib import Path

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.ticker import FixedLocator, NullFormatter, ScalarFormatter

HERE = Path(__file__).resolve().parent
DATA, FIG = HERE / "data", HERE / "figures"
REPORT_DIR = HERE.parent.parent / "figures" / "report"
# Report copy (--report): drawn 1:1 at its print width [inches]; reads saved data only, writes only figures/report/<name>.png.
REPORT_RC = {"font.size": 7, "axes.labelsize": 7, "axes.titlesize": 7, "xtick.labelsize": 6.5, "ytick.labelsize": 6.5,
             "legend.fontsize": 6.5, "axes.linewidth": 0.6, "xtick.major.width": 0.6, "ytick.major.width": 0.6,
             "xtick.minor.width": 0.4, "ytick.minor.width": 0.4, "axes.labelpad": 2, "legend.handlelength": 1.6}
N = 100
TAUS = np.array([220, 390, 700, 1250, 2240])        # response grid (spec §B, F2)
DBETAS = (0.05, 0.1)
NAMES = ("δ", "β₀", "r")
LOWER = np.array([0.6, 0.22, 0.4]); UPPER = np.array([2.0, 0.32, 1.0]); RANGE = UPPER - LOWER
THETA_STAR = np.array([0.8, 0.29, 0.7])
H = np.array([0.14, 0.010, 0.06])
COLORS = ("#1f5fa8", "#c4572a", "#3a8f4a", "#7b4fa0", "#8a6d1f")
LS = {0.05: "--", 0.1: "-"}
Q_IDX = (1, 4)                                       # (Delta beta 0.1, tau 2240): Q channel, masked in P_f panels


def plain_log_ticks(axis, ticks):
    """Plain numbers at the given positions of a log axis (no small exponents)."""
    axis.set_major_locator(FixedLocator(ticks)); axis.set_major_formatter(ScalarFormatter())
    axis.set_minor_formatter(NullFormatter())


def read_csv(path):
    lines = [l.rstrip("\n") for l in open(path) if l.strip() and not l.startswith("#")]
    return lines[0].split(","), [l.split(",") for l in lines[1:]]


def split(y):
    """20-vector -> spread/N[db][tau], P_f[db][tau] as (2, 5) arrays."""
    y = np.asarray(y, float)
    return y[:10].reshape(2, 5), y[10:].reshape(2, 5)


def s2_data():
    cols, rows = read_csv(DATA / "S2_calls.csv")
    i0 = cols.index("wall_s") + 1
    out = {}
    for r in rows:
        out[(int(r[1]), r[2], int(r[3]))] = (np.array(r[i0:i0 + 20], float), np.array(r[i0 + 20:i0 + 40], float),
                                             np.array(r[4:7], float))
    return out


def response_panel(ax_s, ax_p, y, e, color, label, marker=None, lw=1.6, ms=4):
    """Spread/N and P_f against tau/N for both Delta beta, with light ±1 sem bands."""
    S, P = split(y); eS, eP = split(e)
    P, eP = P.copy(), eP.copy()
    P[Q_IDX], eP[Q_IDX] = np.nan, np.nan          # this slot holds <|n1-n2|>/N, not P_f (spec F3)
    for i, db in enumerate(DBETAS):
        for ax, v, ev in ((ax_s, S, eS), (ax_p, P, eP)):
            ax.plot(TAUS / N, v[i], LS[db], color=color, lw=lw, marker=marker, ms=ms,
                    label=f"{label}, Δβ = {db:g}" if ax is ax_s else None)
            ax.fill_between(TAUS / N, v[i] - ev[i], v[i] + ev[i], color=color, alpha=0.18, lw=0)


def fig_mu1(t):
    fig, ax = plt.subplots(1, 3, figsize=(13, 4.2))
    for p in range(3):
        y, e, th = t[(p, "centre", 0)]
        response_panel(ax[0], ax[1], y, e, COLORS[p], f"θ = ({th[0]:g}, {th[1]:g}, {th[2]:g})")
    for a, yl in ((ax[0], "spread Δ̄/N (particles per site)"), (ax[1], "follow fraction P_f (dimensionless)")):
        a.set_xscale("log"); a.set_xlabel("drive period τ/N (inverse hop rate per site)"); a.set_ylabel(yl)
    ax[0].set_title("(a) spread"); ax[1].set_title("(a) follow fraction")
    g = np.zeros((3, 3))
    for p in range(3):
        for j, nm in enumerate(("delta", "beta0", "r")):
            g[p, j] = np.linalg.norm((t[(p, nm, 1)][0] - t[(p, nm, -1)][0]) / (2 * H[j])) * RANGE[j]
    x = np.arange(3)
    for p in range(3):
        ax[2].bar(x + (p - 1) * 0.26, g[p], 0.26, color=COLORS[p], label=f"point {p}")
    ax[2].set_xticks(x, [f"∂y/∂{n}" for n in NAMES]); ax[2].set_ylabel("‖∂y/∂θ̃‖ (response per unit of range)")
    ax[2].set_title("(b) sensitivity norms")
    fig.legend(*ax[0].get_legend_handles_labels(), loc="lower center", ncol=3, fontsize=8, frameon=False,
               bbox_to_anchor=(0.36, -0.08))
    ax[2].legend(loc="upper center", bbox_to_anchor=(0.5, -0.14), ncol=3, fontsize=8, frameon=False)
    fig.tight_layout(rect=(0, 0.08, 1, 1))
    fig.savefig(FIG / "MU1_bridge_as_mutaco_problem.png", dpi=300, bbox_inches="tight"); plt.close(fig)
    return g


def fig_mu2(s3):
    fig, ax = plt.subplots(2, 2, figsize=(10.5, 8.2))
    tg, fr = s3["target_call"], s3["fresh_call"]
    response_panel(ax[0, 0], ax[0, 1], tg["y"], tg["sem"], "black", "target y*(θ*)", marker="o")
    response_panel(ax[0, 0], ax[0, 1], fr["y"], fr["sem"], COLORS[1], "fresh run at θ̂", lw=1.2)
    S, P = split(s3["predicted_response"])
    P = P.copy(); P[Q_IDX] = np.nan
    for i, db in enumerate(DBETAS):
        ax[0, 0].plot(TAUS / N, S[i], ":", color=COLORS[0], lw=1.4, label=f"GP mean at θ̂, Δβ = {db:g}")
        ax[0, 1].plot(TAUS / N, P[i], ":", color=COLORS[0], lw=1.4)
    for a, yl in ((ax[0, 0], "spread Δ̄/N (particles per site)"), (ax[0, 1], "follow fraction P_f (dimensionless)")):
        a.set_xscale("log"); a.set_xlabel("drive period τ/N (inverse hop rate per site)"); a.set_ylabel(yl)
    ax[0, 0].set_title("(a) spread: target vs θ̂"); ax[0, 1].set_title("(a) follow fraction: target vs θ̂")
    ax[0, 0].legend(loc="upper center", bbox_to_anchor=(1.1, -0.16), ncol=3, fontsize=7.5, frameon=False)
    th = np.array(s3["theta_hat"])
    x = np.arange(3)
    ax[1, 0].plot(x, (THETA_STAR - LOWER) / RANGE, "o", color="black", ms=8, label="θ*")
    ax[1, 0].plot(x, (th - LOWER) / RANGE, "D", color=COLORS[1], ms=6, label="θ̂ (B40)")
    ax[1, 0].set_xticks(x, NAMES); ax[1, 0].set_ylim(0, 1); ax[1, 0].set_xlim(-0.5, 2.5)
    ax[1, 0].set_ylabel("(θ − lower)/range (dimensionless)"); ax[1, 0].set_title("(b) recovered parameters")
    ax[1, 0].legend(loc="upper center", bbox_to_anchor=(0.5, -0.1), ncol=2, fontsize=8, frameon=False)
    cols, rows = read_csv(DATA / "S3_observations.csv")
    ph = np.array([r[1] for r in rows]); d = np.array([float(r[2]) for r in rows]); b = np.array([float(r[3]) for r in rows])
    init = np.array(["init" in p for p in ph])
    ax[1, 1].scatter(d[init], b[init], s=22, color="0.55", label="16 Sobol points")
    sc = ax[1, 1].scatter(d[~init], b[~init], s=26, c=np.arange((~init).sum()), cmap="viridis", label="24 sequential points")
    ax[1, 1].plot(*THETA_STAR[:2], "o", mfc="none", mec="black", ms=12, mew=1.6, label="θ*")
    ax[1, 1].plot(*th[:2], "D", color=COLORS[1], ms=7, label="θ̂")
    ax[1, 1].set_xlim(LOWER[0], UPPER[0]); ax[1, 1].set_ylim(LOWER[1], UPPER[1])
    ax[1, 1].set_xlabel("swap rate δ (inverse hop rate)"); ax[1, 1].set_ylabel("mean exit rate β₀ (inverse hop rate)")
    ax[1, 1].set_title("(b) evaluated points in the (δ, β₀) plane")
    plt.colorbar(sc, ax=ax[1, 1], label="sequential round")
    ax[1, 1].legend(loc="upper center", bbox_to_anchor=(0.5, -0.13), ncol=2, fontsize=8, frameon=False)
    fig.tight_layout()
    fig.savefig(FIG / "MU2_mutaco_reconstruction.png", dpi=300, bbox_inches="tight"); plt.close(fig)
    return th, d, b, init


def fig_mu2_report(s3):
    """MU2 at print size (3.40 in): same data, colours and labels; legends in their own rows, no panel titles."""
    fig = plt.figure(figsize=(3.40, 3.74), layout="constrained")
    fig.get_layout_engine().set(w_pad=0.02, h_pad=0.02, hspace=0.0, wspace=0.03)
    gs = fig.add_gridspec(4, 2, height_ratios=(1, 0.36, 1, 0.26))
    a_s, a_p, a_t, a_o = (fig.add_subplot(gs[i, j]) for i in (0, 2) for j in (0, 1))
    leg = [fig.add_subplot(gs[i, :]) for i in (1, 3)]
    for a in leg:
        a.set_axis_off()
    tg, fr = s3["target_call"], s3["fresh_call"]
    response_panel(a_s, a_p, tg["y"], tg["sem"], "black", "target y*(θ*)", marker="o", lw=0.9, ms=2.5)
    response_panel(a_s, a_p, fr["y"], fr["sem"], COLORS[1], "fresh run at θ̂", lw=0.8)
    S, P = split(s3["predicted_response"])
    P = P.copy(); P[Q_IDX] = np.nan
    for i, db in enumerate(DBETAS):
        a_s.plot(TAUS / N, S[i], ":", color=COLORS[0], lw=0.9, label=f"GP mean at θ̂, Δβ = {db:g}")
        a_p.plot(TAUS / N, P[i], ":", color=COLORS[0], lw=0.9)
    for a, yl in ((a_s, "spread Δ̄/N\n(particles per site)"), (a_p, "follow fraction P_f\n(dimensionless)")):
        a.set_xscale("log"); plain_log_ticks(a.xaxis, [2, 5, 10, 20])
        a.set_xlabel("drive period τ/N\n(inverse hop rate per site)"); a.set_ylabel(yl, y=0.42)
    leg[0].legend(*a_s.get_legend_handles_labels(), loc="center", ncol=2, frameon=False, labelspacing=0.2, columnspacing=1.0)
    th, x = np.array(s3["theta_hat"]), np.arange(3)
    a_t.plot(x, (THETA_STAR - LOWER) / RANGE, "o", color="black", ms=4, label="θ*")
    a_t.plot(x, (th - LOWER) / RANGE, "D", color=COLORS[1], ms=3, label="θ̂ (B40)")
    a_t.set_xticks(x, NAMES); a_t.set_ylim(0, 1); a_t.set_xlim(-0.5, 2.5)
    a_t.set_ylabel("(θ − lower)/range\n(dimensionless)")
    rows = read_csv(DATA / "S3_observations.csv")[1]
    init = np.array(["init" in r[1] for r in rows]); d, b = np.array([r[2:4] for r in rows], float).T
    a_o.scatter(d[init], b[init], s=6, color="0.55", label="16 Sobol points")
    sc = a_o.scatter(d[~init], b[~init], s=7, c=np.arange((~init).sum()), cmap="viridis", label="24 sequential points")
    a_o.plot(*THETA_STAR[:2], "o", mfc="none", mec="black", ms=6, mew=0.9, label="θ*")
    a_o.plot(*th[:2], "D", color=COLORS[1], ms=3, label="θ̂")
    a_o.set_xlim(LOWER[0], UPPER[0]); a_o.set_ylim(LOWER[1], UPPER[1])
    a_o.set_xlabel("swap rate δ\n(inverse hop rate)"); a_o.set_ylabel("mean exit rate β₀\n(inverse hop rate)")
    a_o.set_xticks([0.8, 1.2, 1.6, 2.0])
    fig.colorbar(sc, ax=a_o, label="sequential round", location="top", aspect=18, pad=0.03)
    left = leg[1].legend(*a_t.get_legend_handles_labels(), loc="center left", frameon=False, labelspacing=0.2,
                         handlelength=1.0, handletextpad=0.4, borderpad=0)
    leg[1].add_artist(left)
    leg[1].legend(*a_o.get_legend_handles_labels(), loc="center right", ncol=2, frameon=False, labelspacing=0.2,
                  columnspacing=0.8, handlelength=1.0, handletextpad=0.4, borderpad=0)
    fig.savefig(REPORT_DIR / "mutaco.png", dpi=300); plt.close(fig)


def fig_mu3():
    """MU3 benchmark: (a) fresh MAE per target x method with noise floor band, (b) |dtheta|/range per parameter x method
    (pooled over targets, mean and range), (c) best observed MAE vs calls (mean over targets)."""
    from test_mutaco import mu3_table, mu3_verdict, TARGETS, METHODS
    t = mu3_table()
    if not all(t.values()):
        return None
    lab = {"mutaco": "MUTACO B40", "sobol": "Sobol-40 (best observed)", "bo": "scalar BO (qLogNEI)", "npe": "NPE (40 Sobol sims)", "abc": "rejection ABC (40 Sobol sims)"}
    fig, ax = plt.subplots(1, 3, figsize=(13.5, 4.8), layout="constrained")
    w = 0.17
    for j, m in enumerate(METHODS):
        ks = np.array(list(TARGETS))
        ax[0].bar(ks + (j - 2) * w, [t[(k, m)]["mae"] for k in ks], w, color=COLORS[j], label=lab[m])
        rep = [t[(rid, m)]["mae"] for rid in (1, 4, 5)]                       # T1, 3 root seeds (verdict part ii)
        ax[0].bar(4 + (j - 2) * w, np.mean(rep), w, color=COLORS[j], alpha=0.55)
        ax[0].scatter([4 + (j - 2) * w] * 3, rep, s=10, color="black", zorder=3)
        d = np.abs(np.array([t[(k, m)]["dtheta"] for k in ks]))
        ax[1].bar(np.arange(3) + (j - 2) * w, d.mean(0), w, color=COLORS[j])
        ax[1].scatter(np.repeat(np.arange(3) + (j - 2) * w, len(ks)), d.T.ravel(), s=10, color="black", zorder=3)
        calls = [16, 24, 32, 40]
        if m not in ("abc", "npe"):                                     # ABC and NPE use the Sobol simulations (same curve)
            ax[2].plot(calls, [np.mean([t[(k, m)]["best_curve"][n] for k in ks]) for n in calls], "o-", color=COLORS[j])
    for k in TARGETS:
        f = t[(k, "mutaco")]["floor"]
        ax[0].fill_between([k - 0.45, k + 0.45], 0, f, color="0.8", alpha=0.6, lw=0, label="noise floor F" if k == 1 else None)
    ax[0].set_xticks([1, 2, 3, 4], ["T1", "T2", "T3", "T1, 3 seeds\n(mean; dots)"]); ax[0].set_xlabel("hidden target")
    ax[0].set_ylabel("MAE of fresh 10-seed run at θ̂ vs y* (response units)"); ax[0].set_title("(a) held-out response error")
    ax[1].set_xticks(range(3), NAMES); ax[1].set_xlabel("parameter")
    ax[1].set_ylabel("|θ̂ − θ*| / range (dimensionless)"); ax[1].set_title("(b) parameter error (bars: mean; dots: targets)")
    ax[2].set_xlabel("simulator calls"); ax[2].set_ylabel("best observed MAE, mean over targets (response units)")
    ax[2].set_title("(c) budget curve")
    fig.legend(loc="outside lower center", ncol=6, fontsize=8, frameon=False)
    fig.savefig(FIG / "MU3_benchmark.png", dpi=300); plt.close(fig)
    return t, mu3_verdict(t)[:2]


def fig_mu4():
    """Valley maps of the final MUTACO GPs (root seed 2300000), no simulator calls: GP-predicted MAE to y*, minimised over the
    third parameter; top (delta, beta0), bottom (delta, r). White line: predicted MAE = map minimum + noise floor F."""
    from test_mutaco import mu3_table, RUN, TARGETS
    if not all((DATA / f"{RUN[k]}_valley.npz").exists() for k in TARGETS):
        return None
    t = mu3_table()
    v = {k: np.load(DATA / f"{RUN[k]}_valley.npz") for k in TARGETS}
    vmax = float(np.quantile(np.concatenate([v[k]["mae"].min(axis=2).ravel() for k in TARGETS]), 0.95))
    fig, ax = plt.subplots(2, 3, figsize=(12.5, 7.4), sharex=True, layout="constrained")
    out = {}
    for c, k in enumerate(TARGETS):
        m, F = v[k]["mae"], t[(k, "mutaco")]["floor"]
        lev = float(m.min()) + F                                  # valley edge: indistinguishable from the minimum within F
        ok = m <= lev
        ext = [(float(v[k][n][np.any(ok, axis=a)].min()), float(v[k][n][np.any(ok, axis=a)].max())) if ok.any() else None
               for n, a in (("delta", (1, 2)), ("beta0", (0, 2)), ("r", (0, 1)))]
        out[k] = (F, float(m.min()), ext)
        for row, (axis, name, i, yl) in enumerate(((2, "beta0", 1, "mean exit rate β₀ (inverse hop rate)"),
                                                   (1, "r", 2, "slow-bond rate r (inverse hop rate)"))):
            a, z = ax[row, c], m.min(axis=axis).T
            im = a.pcolormesh(v[k]["delta"], v[k][name], z, cmap="viridis", vmin=0, vmax=vmax, shading="gouraud", rasterized=True)
            if z.min() < lev < z.max():
                a.contour(v[k]["delta"], v[k][name], z, levels=[lev], colors="white", linewidths=1.6)
            a.plot(TARGETS[k][0], TARGETS[k][i], "o", mfc="none", mec="black", ms=11, mew=1.8, label="θ*")
            h = t[(k, "mutaco")]["theta_hat"]
            a.plot(h[0], h[i], "D", color=COLORS[1], mec="white", ms=7, label="θ̂ (MUTACO)", clip_on=False)
            if c == 0:
                a.set_ylabel(yl)
        ax[0, c].set_title(f"({'abc'[c]}) target T{k}"); ax[1, c].set_xlabel("swap rate δ (inverse hop rate)")
    fig.colorbar(im, ax=ax, label="GP-predicted MAE to y* (response units)", extend="max")
    h, l = ax[0, 0].get_legend_handles_labels()
    h.append(plt.Line2D([], [], color="0.6", lw=1.6)); l.append("predicted MAE = minimum + F (white line)")
    fig.legend(h, l, loc="outside lower center", ncol=3, fontsize=9, frameon=False)
    fig.savefig(FIG / "MU4_valley_maps.png", dpi=300); plt.close(fig)
    return out


def best_curves(tag):
    """Best observed physical MAE after n = 1..40 calls for one logged run."""
    import json as _j
    from test_mutaco import obs_y
    _, _, y = obs_y(tag)
    ys = np.array(_j.load(open(DATA / f"{tag}_results.json"))["target_call"]["y"])
    return np.minimum.accumulate(np.mean(np.abs(y - ys), axis=1))


def fig_mu5():
    """Budget curves from logged runs: best observed MAE vs calls (lines) and fresh MAE at the final theta_hat (markers at 40+)."""
    from test_mutaco import mu3_table, RUN, BASE, METHODS
    t = mu3_table()
    if not all(t.values()):
        return None
    lab = {"mutaco": "MUTACO", "sobol": "Sobol (also the NPE and ABC simulations)", "bo": "scalar BO (qLogNEI)", "npe": "NPE", "abc": "rejection ABC"}
    fig, ax = plt.subplots(1, 3, figsize=(13, 4.8), sharey=True, layout="constrained")
    n = np.arange(1, 41); out = {}
    for c, (k, rids) in enumerate(((1, (1, 4, 5)), (2, (2,)), (3, (3,)))):
        a = ax[c]
        for j, m in enumerate(METHODS):
            fr = np.array([t[(r, m)]["mae"] for r in rids])
            a.plot(42 + 1.2 * j, fr.mean(), "D", color=COLORS[j], ms=7, mec="white", clip_on=False)
            if m in ("npe", "abc"):
                a.plot([], [], "D", color=COLORS[j], label=lab[m])
                continue
            C = np.array([best_curves(RUN[r] if m == "mutaco" else f"{BASE[r]}_{m}") for r in rids])
            mu = C.mean(0); out[(k, m)] = mu[[15, 23, 31, 39]]
            a.plot(n[15:], mu[15:], color=COLORS[j], lw=2, label=lab[m])
            if len(rids) > 1:
                se = C.std(0, ddof=1) / np.sqrt(len(rids))
                a.fill_between(n[15:], (mu - se)[15:], (mu + se)[15:], color=COLORS[j], alpha=0.16, lw=0)
        F = np.mean([t[(r, "mutaco")]["floor"] for r in rids])
        a.axhspan(0, F, color="0.85", alpha=0.6, lw=0, label="below noise floor F")
        a.plot([], [], "D", color="0.4", label="fresh MAE at final θ̂ (40 calls)")
        a.set_yscale("log"); a.set_ylim(0.002, 0.06); a.set_xlim(15, 48); a.set_xticks([16, 24, 32, 40])
        a.set_xlabel("simulator calls"); a.set_title(f"({'abc'[c]}) target T{k}" + (", mean of 3 root seeds" if k == 1 else ""))
    ax[0].set_ylabel("MAE to y* (response units)")
    h, l = ax[0].get_legend_handles_labels()
    fig.legend(h, l, loc="outside lower center", ncol=4, fontsize=8, frameon=False)
    fig.savefig(FIG / "MU5_budget_curves.png", dpi=300); plt.close(fig)
    return out


def fig_mu6():
    """Slow-bond observability (spec §I): (a) S/N_r vs r, (b) J1 vs r with the MF capacity, (c) recovered r on the wide domain."""
    from test_mutaco import rscan, wide_runs, rc_mf
    s, w = rscan(), wide_runs()
    if s is None or w is None:
        return None
    ib = int(np.argmin(np.abs(s["r"] - 0.7))); rc = rc_mf(s["J1"][ib])
    fig, ax = plt.subplots(1, 3, figsize=(13, 4.8), layout="constrained")
    for a in ax[:2]:
        a.axvspan(rc - 0.01, rc + 0.01, color=COLORS[1], alpha=0.25, lw=0, label="r_c (mean-field capacity = measured J1)")
        a.set_xlabel("slow-bond rate factor r (dimensionless)"); a.set_xlim(0.05, 1.03)
    ax[0].axhspan(0.95, 1.05, color="0.75", alpha=0.6, lw=0, label="S/N = 1 (pure noise)")
    ax[0].axhspan(2.9, 3.1, color=COLORS[2], alpha=0.25, lw=0, label="S/N = 3")
    ax[0].plot(s["r"], s["sn"], "o-", color=COLORS[0], lw=1.8, label="S/N of the response to r ± 0.03")
    ax[0].set_yscale("log"); ax[0].set_ylabel("S/N_r (dimensionless)"); ax[0].set_title("(a) sensitivity to the slow bond")
    o = np.argsort(s["all_r"]); g = np.linspace(0.05, 1.03, 200)
    ax[1].fill_between(s["r"], s["J1"] - s["J1_sem"], s["J1"] + s["J1_sem"], color=COLORS[0], alpha=0.25, lw=0)
    ax[1].plot(s["all_r"][o], s["all_J1"][o], "o-", color=COLORS[0], ms=4, lw=1.4, label="measured J1 (period mean)")
    ax[1].plot(g, g / (1 + g) ** 2, "--", color="black", lw=1.4, label="mean-field capacity r/(1+r)²")
    ax[1].set_ylabel("current J1 (particles per inverse hop rate)"); ax[1].set_title("(b) current of species 1")
    ax[2].plot([0.1, 1], [0.1, 1], "--", color="0.5", lw=1.2, label="r̂ = r*")
    for j, v in enumerate(w.values()):
        ax[2].fill_between([v["r_star"] - 0.02, v["r_star"] + 0.02], *v["ext"][2], color=COLORS[0], alpha=0.22, lw=0,
                           label="valley range of r (predicted MAE ≤ minimum + F)" if j == 0 else None)
        ax[2].plot(v["r_star"], v["theta_hat"][2], "D", color=COLORS[0], ms=9, mec="white", label="MUTACO r̂" if j == 0 else None, clip_on=False)
    ax[2].set_xlim(0.05, 1.03); ax[2].set_ylim(0.05, 1.03)
    ax[2].set_xlabel("true r* (dimensionless)"); ax[2].set_ylabel("recovered r̂ (dimensionless)"); ax[2].set_title("(c) recovery on r ∈ [0.1, 1]")
    for a in ax:
        a.legend(loc="upper center", bbox_to_anchor=(0.5, -0.16), fontsize=8, frameon=False)
    fig.savefig(FIG / "MU6_slow_bond_observability.png", dpi=300); plt.close(fig)
    return s, w, rc


def fig_mu7(w):
    """Valley maps of the two wide-domain runs (as MU4)."""
    fig, ax = plt.subplots(2, 2, figsize=(9, 7.4), sharex=True, layout="constrained")
    V = {t: np.load(DATA / f"{t}_valley.npz") for t in w}
    vmax = float(np.quantile(np.concatenate([v["mae"].min(axis=2).ravel() for v in V.values()]), 0.95))
    for c, (t, v) in enumerate(V.items()):
        m = v["mae"]; lev = float(m.min()) + w[t]["floor"]; st, h = w[t]["theta_star"], w[t]["theta_hat"]
        for row, (axis, name, i, yl) in enumerate(((2, "beta0", 1, "mean exit rate β₀ (inverse hop rate)"), (1, "r", 2, "slow-bond rate factor r"))):
            a, z = ax[row, c], m.min(axis=axis).T
            im = a.pcolormesh(v["delta"], v[name], z, cmap="viridis", vmin=0, vmax=vmax, shading="gouraud", rasterized=True)
            if z.min() < lev < z.max():
                a.contour(v["delta"], v[name], z, levels=[lev], colors="white", linewidths=1.6)
            a.plot(st[0], st[i], "o", mfc="none", mec="black", ms=11, mew=1.8, label="θ*")
            a.plot(h[0], h[i], "D", color=COLORS[1], mec="white", ms=7, label="θ̂ (MUTACO)", clip_on=False)
            if c == 0:
                a.set_ylabel(yl)
        ax[0, c].set_title(f"({'ab'[c]}) r* = {w[t]['r_star']:g}"); ax[1, c].set_xlabel("swap rate δ (inverse hop rate)")
    fig.colorbar(im, ax=ax, label="GP-predicted MAE to y* (response units)", extend="max")
    h, l = ax[0, 0].get_legend_handles_labels()
    h.append(plt.Line2D([], [], color="0.6", lw=1.6)); l.append("predicted MAE = minimum + F (white line)")
    fig.legend(h, l, loc="outside lower center", ncol=3, fontsize=9, frameon=False)
    fig.savefig(FIG / "MU7_wide_valley_maps.png", dpi=300); plt.close(fig)


def main():
    if "--report" in sys.argv:
        REPORT_DIR.mkdir(parents=True, exist_ok=True)
        with plt.rc_context(REPORT_RC):
            fig_mu2_report(json.load(open(DATA / "S3_results.json")))
        return
    FIG.mkdir(exist_ok=True)
    t = s2_data()
    g = fig_mu1(t)
    cap = ["# Stage 23 figure captions (written from data by fig_mutaco.py)", ""]
    cap.append("**MU1 The bridge as a MUTACO problem.** N = 100, α = 1, slow bond at site 50, square drive "
               "β1,2 = β0 ∓ Δβ s(t), Δβ = 0.05 (dashed) and 0.1 (solid); 10 seeds per point (inits empty, all1, all2 cycled), "
               "T = max(200τ, 2×10⁵) after ≥ 20 periods and ≥ 5×10⁴; bands ±1 sem. (a) spread Δ̄/N and follow fraction P_f "
               "against τ/N at θ = (δ, β0, r) = " + ", ".join(f"({p[0]:g}, {p[1]:g}, {p[2]:g})" for p in
                                                          [t[(i, 'centre', 0)][2] for i in range(3)]) +
               f"; P_f at Δβ = 0.1, τ/N = 22.4 is not shown (that channel is ⟨|n1 − n2|⟩/N, spec F3). (b) range-normalised sensitivity norms from central differences (h = 10 % of range); mean over the "
               f"3 points: δ {g[:, 0].mean():.3f}, β0 {g[:, 1].mean():.3f}, r {g[:, 2].mean():.3f}.")
    s3p = DATA / "S3_results.json"
    done = s3p.exists() and "theta_hat" in json.load(open(s3p))
    if done:
        s3 = json.load(open(s3p))
        th, d, b, init = fig_mu2(s3)
        mae = float(np.mean(np.abs(np.array(s3["fresh_call"]["y"]) - np.array(s3["target_call"]["y"]))))
        cap.append("")
        cap.append(f"**MU2 MUTACO reconstruction.** B40 profile (16 scrambled-Sobol + 24 sequential KMC calls, correlated "
                   f"multitask GP, root seed 2 300 000), hidden θ* = (0.8, 0.29, 0.7). (a) target response y*(θ*) (black, "
                   f"one separate call), fresh simulation at θ̂ (orange) and final GP mean at θ̂ (dotted); response MAE "
                   f"of the fresh run {mae:.4f}. (b) θ̂ = ({th[0]:.3f}, {th[1]:.3f}, {th[2]:.3f}) against θ*, normalised "
                   f"to the domain δ ∈ [0.6, 2], β0 ∈ [0.22, 0.32], r ∈ [0.4, 1]; right: the {init.sum()} initial and "
                   f"{(~init).sum()} sequential points in the (δ, β0) plane.")
    mu3 = fig_mu3()
    if mu3:
        from test_mutaco import METHODS as METHODS_
        t, (surv, wins) = mu3
        rows = "; ".join(f"T{k} = {k_t}: " + ", ".join(f"{m} {t[(k, m)]['mae']:.4f}" for m in METHODS_)
                         + f" (F = {t[(k, 'mutaco')]['floor']:.4f})" for k, k_t in ((1, (0.8, 0.29, 0.7)), (2, (1.2, 0.315, 0.8)), (3, (0.65, 0.26, 0.9))))
        cap += ["", "**MU3 MUTACO against equal-budget baselines.** Three hidden targets, 40 KMC calls per method, the same 16 "
                "scrambled-Sobol initial points per target; MUTACO B40, Sobol-40 with the best observed match, scalar BoTorch "
                "GP + qLogNEI on the response MAE, NPE (sbi defaults, same 40 Sobol simulations, posterior mean), rejection ABC (10 of the 40 Sobol simulations, Epanechnikov weights, posterior mean). (a) MAE of a fresh 10-seed simulation at θ̂ against y*; grey band = noise floor "
                f"F (expected MAE at θ̂ = θ*). {rows}. (b) |θ̂ − θ*|/range per parameter, mean over targets (dots: targets). "
                "(c) best observed MAE against the number of calls, mean over targets. Verdict by the rule fixed in spec §H: "
                f"MUTACO {'survives' if surv else 'does not survive'} (lowest fresh MAE on targets {wins or 'none'})."]
    mu4 = fig_mu4() if mu3 else None
    if mu4:
        txt = "; ".join(f"T{k}: F = {F:.4f}, lowest predicted MAE {lo:.4f}, region within F of it " + (", ".join(f"{n} {e[0]:.3g} to {e[1]:.3g}" for n, e in zip(NAMES, ext)) if ext[0] else "empty")
                        for k, (F, lo, ext) in mu4.items())
        cap += ["", "**MU4 Valley maps.** Final MUTACO surrogate (GP mean, no extra simulations) for the three targets: predicted MAE to y* "
                "minimised over r (top, (δ, β0) plane) and over β0 (bottom, (δ, r) plane). White line: map minimum plus the noise floor F; "
                f"extents on the grid: {txt}. Colour scale capped at the 95 % quantile. The T1 map is a refit of the stored 40 observations "
                "(its GP was not saved; close to the stored run, not identical: data/S3_valley_refit_check.json)."]
    b5 = fig_mu5()
    if b5:
        cap += ["", "**MU5 Budget curves.** Lines: best observed MAE to y* against the number of KMC calls (calls 1 to 16 are the shared initial design); "
                "T1 is the mean over 3 root seeds with ± sd/√3 bands, T2 and T3 are single runs. NPE and ABC use the Sobol simulations, so the Sobol line is also theirs. "
                "Diamonds right of 40 calls: MAE of a fresh 10-seed run at each method's final θ̂ (not comparable point by point with the lines: the observed best is a minimum of noisy values). "
                "Grey: below the noise floor F. Best observed MAE at 16/24/32/40 calls: " +
                "; ".join(f"T{k} {m} " + "/".join(f"{x:.4f}" for x in v) for (k, m), v in b5.items()) + "."]
    b6 = fig_mu6()
    if b6:
        s, w, rc = b6
        fig_mu7(w)
        cap += ["", "**MU6 When does the slow bond become visible?** N = 100, δ = 0.8, β0 = 0.29, 10 seeds per point, same 20 responses as MU1. (a) signal-to-noise ratio of the response "
                "change between r + 0.03 and r − 0.03: " + ", ".join(f"r = {r:g}: {x:.2f}" for r, x in zip(s["r"], s["sn"])) +
                f". (b) period-mean current J1 (mean over the 10 drive points, band ± 1 sem) and the mean-field bond capacity r/(1+r)²; the vertical band marks r_c = {rc:.3f}, where the capacity equals J1 at r = 0.7. "
                "(c) MUTACO B40 on the wide domain r ∈ [0.1, 1]: " + "; ".join(f"r* = {v['r_star']:g}: r̂ = {v['theta_hat'][2]:.3f}, valley r {v['ext'][2][0]:.2f} to {v['ext'][2][1]:.2f}, fresh MAE {v['mae']:.4f} ± {v['mae_err']:.4f} (F = {v['floor']:.4f})" for v in w.values()) + ".",
                "", "**MU7 Valley maps on the wide domain.** As MU4, for the two runs of MU6(c): GP-predicted MAE to y* minimised over r (top) and over β0 (bottom); white line: map minimum plus F; no extra simulations."]
    (DATA / "captions.md").write_text("\n".join(cap) + "\n", encoding="utf-8")
    print("figures: MU1" + (", MU2" if done else " (MU2 waits for S3)") + (", MU3" if mu3 else " (MU3 waits for S4)") + (", MU4" if mu4 else "") + (", MU5" if b5 else "") + (", MU6, MU7" if b6 else " (MU6, MU7 wait for S5)")
          + " -> figures/; captions -> data/captions.md")


if __name__ == "__main__":
    main()
