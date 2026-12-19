"""Presentation figures of the one-species stage (compact version of the PE/PK/PC parts of
'1) One-Species TASEP Exact/fig_validation_1species.py' and
'2) One-Species BKL Monte Carlo/fig_validation_kmc_1species.py', and of the slide figures
PS1, PS2 of '4) One-Species Shock/fig_shock_1species.py'; same style, same data,
identical PNGs). All figures use the common slide style RC (same dict as PRES_RC in the full
scripts): no title, inward ticks on all four sides with minor ticks, one set of font sizes,
short frameless legend (8 pt), no numbers in the plot area (the caption text is written by
the full scripts to the data/fig_summary*.txt files).

  python fig_1species.py

Reads only existing data (no simulation): the exact CSVs PE1, PE2, PE4 in folder 1 'data/',
the KMC outputs in folder 2 'data/' (made by the two full scripts), and the exact current
J_N from tasep1_exact.py in this folder. Writes, overwriting in place:
  1) .../figures/PE1, PE2        2) .../figures/PK1, PK2
  3) Comparison of BKL and Exact/PC1, PK3, PK5, PC2 (PC2 = backup slide)
  4) .../figures/PS1, PS2 (slide versions: E3 only, legend = point names; PS2: S-b at N = 400 from
     all 14 seed sets pooled, M = 5600, whole grid); the fit windows are read from
     4) .../data/shock_fits.csv, the runs from 4) .../data/E_*_cw.csv (pass 2) and, for the
     12 validation sets of S-b, E_Sb_N400_s<seed>.csv (pass 1 only)
"""

import os
import sys

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
from mpl_toolkits.axes_grid1 import make_axes_locatable  # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import tasep1_exact as EX  # noqa: E402

ROOT = os.path.join(HERE, "..")
D1 = os.path.join(ROOT, "1) One-Species TASEP Exact")
D2 = os.path.join(ROOT, "2) One-Species BKL Monte Carlo")
D3 = os.path.join(ROOT, "3) Comparison of BKL and Exact")
D4 = os.path.join(ROOT, "4) One-Species Shock")
N, DPI = 100, 300
PHASES = EX.PHASE_POINTS                                   # LD, HD, MC, coex
COL = {"LD": "C0", "HD": "C1", "MC": "C2", "coex": "C3"}
GRID10 = np.round(np.arange(0.05, 0.951, 0.10), 2)
I = np.arange(1, N + 1)
RC = {"font.size": 10, "axes.labelsize": 10, "xtick.labelsize": 9, "ytick.labelsize": 9,
      "legend.fontsize": 8, "legend.frameon": False,
      "xtick.direction": "in", "ytick.direction": "in", "xtick.top": True,
      "ytick.right": True, "xtick.minor.visible": True, "ytick.minor.visible": True,
      "xtick.major.size": 5, "ytick.major.size": 5, "xtick.minor.size": 2.5,
      "ytick.minor.size": 2.5}
plt.rcParams.update(RC)


def save(fig, path):
    fig.savefig(path, dpi=DPI, bbox_inches="tight")
    plt.close(fig)
    print(f"wrote {path}")


def csv(path):
    """Columns of a '#'-commented CSV with one header row."""
    with open(path) as f:
        rows = [line for line in f if not line.startswith("#")][1:]
    return np.loadtxt(rows, delimiter=",", unpack=True)


def kmc(name, d=D2):
    """{section: rows} of a tasep1 (tasep1_shock) output file in folder 2 (4) 'data/'."""
    out, sec, head = {}, None, False
    with open(os.path.join(d, "data", name + ".csv")) as f:
        for line in f:
            line = line.rstrip("\n")
            if line.startswith("# ["):
                sec, head = line[3:line.index("]")], True
                out[sec] = []
            elif sec and not line.startswith("#"):
                if head:
                    head = False
                else:
                    out[sec].append(line.split(","))
    return out


def q(out, name):
    """(mean, error) of a [current] row."""
    row = next(r for r in out["current"] if r[0].startswith(name))
    return float(row[1]), float(row[2])


def prof(p):
    return np.array(kmc(f"K5_N{N}_{p}")["profile"], float)


def bounds(ax, col="k"):
    lw = (2, 1.2) if col == "k" else (1.5, 1)
    ax.plot([0, 0.5], [0, 0.5], col + "-", lw=lw[0])
    ax.plot([0.5, 0.5], [0.5, 1], col + "--", lw=lw[1])
    ax.plot([0.5, 1], [0.5, 0.5], col + "--", lw=lw[1])


def sci(ax):
    ax.minorticks_on()
    ax.tick_params(which="both", direction="in", top=True, right=True)
    ax.tick_params(which="major", length=5)
    ax.tick_params(which="minor", length=2.5)


def zline(label, z):
    z = np.asarray(z)
    print(f"{label}: {z.size} points, chi2/dof = {np.mean(z ** 2):.2f}, "
          f"max |z| = {np.max(np.abs(z)):.2f}")


def profile_axes(ax):
    ax.set(xlim=(1, N), ylim=(0, 1), xlabel="site $i$", ylabel=r"$\rho(i)$")
    ax.legend(loc="upper center", ncol=4)


def rho_map(fig, ax, data, mesh=None):
    if mesh is None:
        m = ax.imshow(data, origin="lower", extent=[0, 1, 0, 1], cmap="coolwarm", vmin=0, vmax=1)
    else:
        m = ax.pcolormesh(mesh, mesh, data, cmap="coolwarm", vmin=0, vmax=1)
    fig.colorbar(m, ax=ax, label=r"$\rho_{\rm bulk}$")
    bounds(ax)
    ax.set(xlim=(0, 1), ylim=(0, 1), xlabel=r"$\alpha$", ylabel=r"$\beta$", aspect="equal")


def main():
    ex_prof = dict(zip(PHASES, csv(os.path.join(D1, "data", f"PE1_exact_profiles_N{N}.csv"))[1:]))

    # PE1: exact profiles
    fig, ax = plt.subplots(figsize=(5, 3.8))
    for p in PHASES:
        ax.plot(I, ex_prof[p], label=p)
    profile_axes(ax)
    save(fig, os.path.join(D1, "figures", f"PE1_exact_profiles_N{N}.png"))

    # PE2: exact bulk density, 19 x 19 grid
    a, _, rb, _ = csv(os.path.join(D1, "data", f"PE2_exact_rho_bulk_N{N}_19x19.csv"))
    g = a[::19]
    fig, ax = plt.subplots(figsize=(5, 4.2))
    rho_map(fig, ax, rb.reshape(19, 19).T, np.concatenate([g - 0.025, [g[-1] + 0.025]]))
    save(fig, os.path.join(D1, "figures", f"PE2_exact_rho_bulk_N{N}.png"))

    # PK1: KMC profiles (dots: every 2nd site; band: +-1 sigma of every site)
    kp = {p: prof(p) for p in PHASES}
    fig, ax = plt.subplots(figsize=(5, 3.8))
    for p in PHASES:
        ax.fill_between(I, kp[p][:, 1] - kp[p][:, 2], kp[p][:, 1] + kp[p][:, 2], color=COL[p],
                        alpha=0.25, lw=0)
        ax.plot(I[::2], kp[p][::2, 1], "o", color=COL[p], ms=2.5, label=p)
    profile_axes(ax)
    save(fig, os.path.join(D2, "figures", f"PK1_kmc_profiles_N{N}.png"))

    # PC1: exact lines, KMC points, deviation z per site
    fig, (ax, axr) = plt.subplots(2, 1, figsize=(5, 4.8), sharex=True,
                                  gridspec_kw={"height_ratios": [3, 1.3], "hspace": 0.08})
    zs = []
    for p in PHASES:
        c = COL[p]
        ax.plot(I, ex_prof[p], "-", color=c, lw=1.2)
        ax.plot([], [], "s", color=c, ms=5, label=p)
        ax.plot(I[1::3], kp[p][1::3, 1], "o", mfc="white", mec=c, ms=3.2, mew=0.9)
        zs.append((kp[p][:, 1] - ex_prof[p]) / kp[p][:, 2])
        axr.plot(I, zs[-1], ".", color=c, ms=2.5)
    ax.plot([], [], "k-", lw=1.2, label="exact")
    ax.plot([], [], "o", mfc="white", mec="k", ms=3.2, label="KMC")
    ax.legend(loc="upper center", ncol=3)
    ax.set(xlim=(1, N), ylim=(0, 1), ylabel=r"$\rho(i)$")
    axr.axhspan(-3, 3, color="0.9", zorder=0)
    axr.axhline(0, color="k", lw=0.6)
    axr.set(ylim=(-5, 5), yticks=[-3, 0, 3], xlabel="site $i$", ylabel="$z$")
    save(fig, os.path.join(D3, f"PC1_profiles_kmc_vs_exact_N{N}.png"))
    zline("PC1 per-site deviation, 4 phases x 100 sites (20-block errors)", np.concatenate(zs))

    # PK2 + PC2: KMC bulk density on the 10 x 10 grid, signed deviation z from exact (PE4)
    rho = np.array([[q(kmc(f"PK2_a{a:.2f}_b{b:.2f}"), "rho_bulk") for b in GRID10]
                    for a in GRID10])
    rho_ex = csv(os.path.join(D1, "data", f"PE4_exact_rho_bulk_N{N}_10x10.csv"))[2].reshape(10, 10)
    fig, ax = plt.subplots(figsize=(5, 4.2))
    rho_map(fig, ax, rho[:, :, 0].T)
    save(fig, os.path.join(D2, "figures", f"PK2_kmc_rho_bulk_N{N}.png"))
    z = (rho[:, :, 0] - rho_ex) / rho[:, :, 1]
    fig, (ax, axh) = plt.subplots(1, 2, figsize=(7.2, 3.4),
                                  gridspec_kw={"width_ratios": [1.6, 1], "wspace": 0.55})
    m = ax.imshow(z.T, origin="lower", extent=[0, 1, 0, 1], cmap="RdBu_r", vmin=-3, vmax=3)
    cax = make_axes_locatable(ax).append_axes("right", size="5%", pad=0.08)
    fig.colorbar(m, cax=cax, label="$z$", ticks=[-3, -2, -1, 0, 1, 2, 3])
    bounds(ax)
    ax.set(xlim=(0, 1), ylim=(0, 1), xlabel=r"$\alpha$", ylabel=r"$\beta$", aspect="equal")
    zb = np.arange(-4, 4.01, 0.5)
    axh.hist(np.clip(z.ravel(), zb[0], zb[-1]), bins=zb, density=True, color="0.8",
             edgecolor="0.45", lw=0.6)
    u = np.linspace(-4, 4, 400)
    axh.plot(u, np.exp(-u ** 2 / 2) / np.sqrt(2 * np.pi), "k-", lw=1.2)
    axh.set(xlim=(-4, 4), ylim=(0, 0.6), xlabel="$z$", ylabel="probability density")
    axh.set_box_aspect(1)
    save(fig, os.path.join(D3, f"PC2_rho_bulk_kmc_vs_exact_N{N}.png"))
    print(f"PC2 z: chi2/dof = {np.mean(z ** 2):.2f}, mean = {np.mean(z):+.2f}, "
          f"std = {np.std(z):.2f}, {int(np.sum(z > 0))} of {z.size} positive")

    # PK3: current vs system size (HD omitted: J_HD = J_LD); KMC errors < dot size
    Ns = (2, 3, 4, 5, 6, 8, 10, 12, 15, 20, 25, 30, 40, 50, 60, 70, 80, 90, 100, 110, 120)
    fig, ax = plt.subplots(figsize=(5, 3.8))
    zs = []
    for p in ("LD", "MC", "coex"):
        a, b = PHASES[p]
        ax.plot(np.arange(2, 121), [EX.current(n, a, b) for n in range(2, 121)], "-",
                color=COL[p], lw=1.2, label=p + (" (= HD)" if p == "LD" else ""))
        J = np.array([q(kmc(f"PK3_{p}_N{n}"), "J_exit") for n in Ns])
        ax.plot(Ns, J[:, 0], "o", color=COL[p], ms=3.5, zorder=5)
        zs += [(j - EX.current(n, a, b)) / e for n, (j, e) in zip(Ns, J)]
    for Jinf in (0.25, 0.16):
        ax.axhline(Jinf, color="0.6", ls=":", lw=0.9, zorder=0)
    ax.plot([], [], "o", color="k", ms=3.5, label="KMC")
    ax.plot([], [], "-", color="k", lw=1.2, label="exact")
    ax.plot([], [], ":", color="0.6", lw=0.9, label=r"$N\to\infty$")
    ax.set(xlim=(0, 122), ylim=(0.10, 0.36), xlabel="system size $N$", ylabel="current $J$")
    ax.legend(loc="upper right")
    save(fig, os.path.join(D3, "PK3_kmc_current_vs_N.png"))
    zline("PK3 J_KMC vs exact J_N, 3 phases x 21 sizes", zs)

    # PK5: rms error of J over 20 seeds vs T at the MC point, fit c/sqrt(T)
    ns, (a, b) = 20, PHASES["MC"]
    T = 1e5 * np.array([0.1, 0.2, 0.3, 0.5, 0.75, 1, 1.5, 2, 3, 4, 5, 6, 7, 8, 9, 10])
    J_ex = EX.current(N, a, b)
    rms = np.array([np.sqrt(np.mean([(q(kmc(f"PK5_T{t:.0f}_s{k}"), "J_exit")[0] - J_ex) ** 2
                                     for k in range(ns)])) for t in T])
    rel = 1 / np.sqrt(2 * ns)
    x, w = T ** -0.5, 1 / (rel * rms) ** 2
    c, dc = np.sum(w * x * rms) / np.sum(w * x * x), 1 / np.sqrt(np.sum(w * x * x))
    fig, ax = plt.subplots(figsize=(5, 3.8))
    Tf = np.linspace(5e3, 1.05e6, 600)
    yf = 1e3 * c / np.sqrt(Tf)
    ax.fill_between(Tf / 1e5, yf * (1 - rel), yf * (1 + rel), color="0.78", alpha=0.6, lw=0,
                    label="expected scatter")
    ax.plot(Tf / 1e5, yf, "k-", lw=1.2, label=r"fit $c/\sqrt{T}$")
    for s in (-1, 1):
        ax.plot(Tf / 1e5, yf * (1 + s * rel), color="0.55", lw=0.6)
    ax.plot(T / 1e5, 1e3 * rms, "o", color=COL["MC"], ms=3.5, zorder=5, label="KMC")
    ax.set(xlim=(0, 10.5), ylim=(0, None),
           xlabel=r"measuring time $T$ ($10^5$/hop rate)", ylabel=r"error of $J$ ($10^{-3}$)")
    ax.legend(loc="upper right")
    save(fig, os.path.join(D3, "PK5_kmc_J_error_vs_T.png"))
    print(f"PK5 c = {c:.4f} +/- {dc:.4f}, chi2 = {np.sum(w * (rms - c * x) ** 2):.1f} "
          f"for {len(T) - 1} dof")


# ---- shock stage: PS1, PS2 (slide) ----------------------------------------------------------

SHOCK = {"E_Sa_N200": "S-a", "E_Sb_N400": "S-b", "E_Sc_N400": "S-c", "E_Sd_N400": "S-d"}
SCOL = {"S-a": "C0", "S-b": "C1", "S-c": "C2", "S-d": "C3"}


def moments(x):
    """Per-time mean, variance and their errors (variance error from the 4th moment)."""
    M, m, v = x.shape[0], x.mean(0), x.var(0, ddof=1)
    m4 = np.mean((x - m) ** 4, axis=0)
    return m, v, np.sqrt(v / M), np.sqrt(np.maximum((m4 - v ** 2 * (M - 3) / (M - 1)) / M,
                                                    1e-300))


def wline(t, y, s):
    """Weighted straight line: (c0, c1)."""
    w = 1 / s ** 2
    A = np.vstack([np.ones_like(t), t]).T
    C = np.linalg.inv(A.T @ (A * w[:, None]))
    return C @ (A.T @ (w * y))


def shock_fit(x, t, sel):
    """Fits of mean and variance, B = 200 bootstrap resamples of the runs (rng 371)."""
    _, _, sm, sv = moments(x)
    idx = np.random.default_rng(371).integers(0, x.shape[0], size=(200, x.shape[0]))
    lines = [(wline(t[sel], xb.mean(0)[sel], sm[sel]), wline(t[sel], xb.var(0, ddof=1)[sel],
                                                             sv[sel])) for xb in (x[i] for i in idx)]
    m, v, _, _ = moments(x)
    (c0m, vel), (c0v, s2) = wline(t[sel], m[sel], sm[sel]), wline(t[sel], v[sel], sv[sel])
    return {"m": m, "var": v, "c0m": c0m, "v": vel, "c0v": c0v, "D": s2 / 2, "lines": lines,
            "v_boot": np.std([l[0][1] for l in lines], ddof=1),
            "D_boot": np.std([l[1][1] / 2 for l in lines], ddof=1)}


def shock_file(name):
    """Runs of one ensemble file: header dict, t, n (runs x times), E3 (runs x times)."""
    o = kmc(name, D4)
    hd = {}
    with open(os.path.join(D4, "data", name + ".csv")) as f:
        for line in f:
            if line.startswith("# ") and " = " in line:
                k, v = line[2:].rstrip("\n").split(" = ", 1)
                hd[k.strip()] = v
    t = np.array([float(r[1]) for r in o["grid"]])
    return hd, t, np.array(o["runs"], float)[:, 1:], np.array(o["runs_E3"], float)[:, 1:]


def shock():
    win = {}
    with open(os.path.join(D4, "data", "shock_fits.csv")) as f:
        for r in (line.split(",") for line in f if line.startswith("E_")):
            win[r[0]] = (float(r[8]), float(r[9]))
    E = {}
    for name, p in SHOCK.items():
        hd, t, n, x3 = shock_file(name + "_cw")
        N, a, b = int(hd["N"]), float(hd["alpha"]), float(hd["beta"])
        init = hd["init"]                  # "bernoulli: sites 1..x0 occupied with ..." or wall
        x_ref = int(init.split("..")[1].split()[0]) if init.startswith("bernoulli") else N / 2
        sel = (t >= win[name][0]) & (t <= win[name][1])
        E[name] = dict(p=p, N=N, a=a, b=b, T=float(hd["T"]), t=t, sel=sel, x_ref=x_ref,
                       F3=shock_fit(x3, t, sel), x3=x3)
    # S-b, N = 400: the 14 seed sets (first seeds, repeat, 12 validation sets) pooled
    sets = [E["E_Sb_N400"]["x3"], shock_file("E_Sb_N400_s1100000_cw")[3]]
    sets += [shock_file(f"E_Sb_N400_s{2000000 + 1000 * k}")[3] for k in range(1, 13)]
    xp = np.vstack(sets)
    t = E["E_Sb_N400"]["t"]
    pooled = shock_fit(xp, t, np.ones(t.size, bool))
    t_max = max(e["T"] for e in E.values() if e["p"] != "S-a")
    for which in ("PS1", "PS2"):
        fig, ax = plt.subplots(figsize=(5, 3.8))
        for e in E.values():
            F3, p, col = e["F3"], e["p"], SCOL[e["p"]]
            sel = e["sel"]
            pool = which == "PS2" and p == "S-b"
            if pool:
                F3, sel = pooled, np.ones(e["t"].size, bool)
            t = e["t"]
            show = t <= t_max
            y = (F3["m"] - e["x_ref"]) if which == "PS1" else F3["var"]
            ax.plot(t[show], y[show], "o", color=col, ms=2.6, zorder=5)
            tl = np.linspace(t[sel][0], min(t[sel][-1], t_max), 50)
            j = 0 if which == "PS1" else 1
            band = np.std(np.array([l[j][0] + l[j][1] * tl for l in F3["lines"]]), ddof=1, axis=0)
            if which == "PS1":
                line = F3["c0m"] + F3["v"] * tl - e["x_ref"]
            else:
                line = F3["c0v"] + 2 * F3["D"] * tl
            ax.fill_between(tl, line - band, line + band, color=col, alpha=0.18, lw=0)
            ax.plot(tl, line, "-", color=col, lw=1.1, label=p)
        if which == "PS1":
            ax.set(xlim=(0, t_max), ylim=(-220, 420), xlabel="$t$ (1/hop rate)",
                   ylabel=r"$\langle x_s\rangle - x_s(0)$ (sites)")
        else:
            ax.set(xlim=(0, t_max), ylim=(0, 700), xlabel="$t$ (1/hop rate)",
                   ylabel=r"${\rm Var}[x_s]$ (sites$^2$)")
        ax.legend(fontsize=8, loc="upper left", frameon=False)
        sci(ax)
        save(fig, os.path.join(D4, "figures", "PS1_shock_mean_position.png" if which == "PS1"
                               else "PS2_shock_variance.png"))


if __name__ == "__main__":
    main()
    shock()
