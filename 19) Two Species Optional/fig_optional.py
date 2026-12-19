"""Figures of stage 19 (OPTIONAL_FIGURES.md) -> figures/*.png and data/fig_summary_optional.txt."""
import os
import shutil

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

import optional as o

FIG = os.path.join(o.HERE, "figures")
COLLECT = os.path.join(os.path.dirname(o.CODE), "figures", os.path.basename(o.HERE))
summary = []


def save(fig, name, caption):
    fig.tight_layout()
    fig.savefig(os.path.join(FIG, name), dpi=300)
    plt.close(fig)
    shutil.copy2(os.path.join(FIG, name), os.path.join(COLLECT, name))
    summary.append(f"{name}: {caption}")


def col(rows, key):
    return np.array([float(r[key]) for r in rows])


def band(ax, x, y, e, **kw):
    line, = ax.plot(x, y, **kw)
    ax.fill_between(x, y - 2 * e, y + 2 * e, alpha=0.25, color=line.get_color(), lw=0)
    return line


E26 = o.read_csv("E26_currents.csv")
MF = o.read_csv("mf_light.csv")
EX = o.read_csv("exact_light_N8.csv")


def pick(rows, **want):
    out = [r for r in rows if all((r[k] == v) if isinstance(v, str) else float(r[k]) == v for k, v in want.items())]
    return sorted(out, key=lambda r: float(r["T"]))


def fo1():
    fig, (a, b) = plt.subplots(1, 2, figsize=(10, 4))
    for N, marker in ((100, "o"), (400, "s")):
        r = pick(E26, family="O1", N=N, alpha=1)
        T, J, e = col(r, "T"), col(r, "J"), col(r, "eJ")
        band(a, T, J, e, marker=marker, ms=4, label=f"KMC N = {N}")
        s = J <= 0.25
        b.plot(1 / T[s], 0.5 * (1 + np.sqrt(1 - 4 * J[s])), marker, ms=4, label=f"KMC N = {N}, from J")
    r = pick(EX, alpha=1)
    a.plot(col(r, "T"), col(r, "J"), "k:", label="exact N = 8")
    r = pick(MF, N=400, alpha=1)
    a.plot(col(r, "T"), col(r, "J"), "--", color="gray", label="mean field N = 400")
    for y in (0.25, 0.125):
        a.axhline(y, color="k", lw=0.6)
    a.set(xscale="log", xlabel="period T (inverse hop rate)", ylabel="mean exit current J (particles per unit time)")
    f5 = o.read_csv("PSS_fig5.csv")
    b.plot(col(f5, "nu"), col(f5, "rho_eff"), "k-", lw=1, label="Popkov et al. 2008, Fig. 5")
    b.axhline(1 - o.LAMBDA_C, color="k", lw=0.6, ls="--")
    b.set(xlabel="frequency ν = 1/T (hop rate units)", ylabel="effective exit density", xlim=(0, 0.52))
    a.legend(fontsize=8)
    b.legend(fontsize=8)
    save(fig, "FO1_traffic_light_current.png",
         "One-species traffic light, entry rate 1, duty 1/2. Left: exit current against period (horizontal lines 1/4 "
         "and 1/8); exact result for 8 sites and lattice mean field. Right: effective exit density from the current "
         "against frequency, with the Monte Carlo curve of Popkov, Salerno and Schuetz (dashed line 1 - lambda_c). "
         "Bands: two standard errors.")


def fo2():
    fig, ax = plt.subplots(figsize=(5.5, 4))
    for N, marker in ((100, "o"), (400, "s")):
        r = pick(E26, family="O2", N=N, alpha=0.3)
        band(ax, 1 / col(r, "T"), col(r, "rho"), col(r, "erho"), marker=marker, ms=4, label=f"KMC N = {N}")
    r = pick(MF, N=400, alpha=0.3)
    ax.plot(1 / col(r, "T"), col(r, "rho"), "--", color="gray", label="mean field N = 400")
    ax.axvline(0.051, color="k", lw=0.8, label="ν* of Popkov et al. (Monte Carlo)")
    ax.axvline(0.063, color="k", lw=0.8, ls=":", label="ν* of Popkov et al. (mean field)")
    ax.set(xlabel="frequency ν = 1/T (hop rate units)", ylabel="time-averaged density", xlim=(0, 0.1))
    ax.legend(fontsize=8)
    save(fig, "FO2_light_transition.png",
         "Entry rate 0.3: mean density against light frequency; the jump from the high- to the low-density phase.")


def fo3():
    fig, ax = plt.subplots(figsize=(5.5, 4))
    for T, marker in ((100, "o"), (400, "s")):
        r = sorted([x for x in E26 if x["family"] == "O3" and float(x["T"]) == T], key=lambda x: float(x["alpha"]))
        band(ax, col(r, "alpha"), col(r, "J"), col(r, "eJ"), marker=marker, ms=4, label=f"KMC T = {T}")
    a = np.linspace(0.08, 0.3, 100)
    ax.plot(a, a * (1 - a), "k:", label="input current α(1 − α)")
    ax.axhline(0.125, color="k", lw=0.6, label="1/8")
    ax.axvline(o.LAMBDA_C, color="k", lw=0.8, ls="--", label="λ_c")
    ax.set(xlabel="entry rate α", ylabel="mean exit current J", ylim=(0.06, 0.2))
    ax.legend(fontsize=8)
    save(fig, "FO3_critical_input.png", "Exit current against entry rate, 400 sites; lambda_c = (2 - sqrt 2)/4.")


def fo4():
    fig, ax = plt.subplots(figsize=(7, 4))
    profs = []
    for k in range(4):
        r1, *_ = o.cround().phase_profile(o.cround().read_output(o.raw(f"O4_T100_s{k}")))
        profs.append(r1)
    p = np.mean(profs, axis=0)
    K = len(p)
    for frac in (0, 0.25, 0.5, 0.75):
        ax.plot(np.arange(1, p.shape[1] + 1), p[int(frac * K)], lw=1, label=f"time in period = {frac:g} T")
    ax.axhline(1 - o.LAMBDA_C, color="k", lw=0.8, ls="--", label="1 − λ_c")
    ax.set(xlabel="site", ylabel="density")
    ax.legend(fontsize=8)
    save(fig, "FO4_sawtooth_profile.png", "Density profiles at four times of the period, T = 100, 400 sites, entry rate 1.")


def e21():
    pts, w = o.read_csv("E21_points.csv"), o.read_csv("E21_widths.csv")
    exa = o.read_csv("exact_static.csv")
    fig, (a, b) = plt.subplots(1, 2, figsize=(10, 4))
    fig2, c = plt.subplots(figsize=(5.5, 4))
    fig3, d = plt.subplots(figsize=(5.5, 4))
    for N in (50, 100, 200, 400):
        r = [x for x in pts if int(x["N"]) == N]
        beta, m, e = col(r, "beta"), col(r, "m1"), col(r, "em1")
        norm = (m - m[-1]) / (m[0] - m[-1])
        band(a, beta, norm, e / (m[0] - m[-1]), marker="o", ms=3, label=f"N = {N}")
        band(c, beta, col(r, "chi"), col(r, "echi"), marker="o", ms=3, label=f"N = {N}")
        d.plot(beta, col(r, "U"), "o-", ms=3, label=f"N = {N}")
    for N in (8, 10):
        r = [x for x in exa if int(x["N"]) == N]
        m = col(r, "m1")
        a.plot(col(r, "beta"), (m - m[-1]) / (m[0] - m[-1]), "--", lw=1, label=f"exact N = {N}")
    for x in (0.2735, 0.284):
        a.axvline(x, color="k", lw=0.6, ls=":")
    a.set(xlabel="exit rate β", ylabel="normalised order parameter")
    a.legend(fontsize=8)
    N = col(w, "N")
    for key, ekey, label, marker in (("w8020", "e_w", "80–20 width", "o"), ("w_chi", "e_wchi", "susceptibility FWHM", "s")):
        y, e = col(w, key), col(w, ekey)
        b.plot(N, y, marker, label=label)
        b.fill_between(N, y - 2 * e, y + 2 * e, alpha=0.25, lw=0)
    y0 = col(w, "w8020")[0]
    b.plot(N, y0 * (N / N[0]) ** -0.63, "k--", lw=0.8, label="slope −0.63 (Erickson et al.)")
    b.plot(N, y0 * (N / N[0]) ** -1.0, "k:", lw=0.8, label="slope −1")
    b.set(xscale="log", yscale="log", xlabel="system size N (sites)", ylabel="width in β")
    b.legend(fontsize=8)
    save(fig, "FS1_order_and_width.png",
         "Static two-species bridge. Left: order parameter <|m|>, normalised between beta = 0.24 and 0.31 (dotted "
         "lines 0.2735 and 0.284 of Erickson et al.). Right: width of the crossover against size. Bands: two standard errors.")
    c.set(xlabel="exit rate β", ylabel="susceptibility N(<m²> − <|m|>²)")
    c.legend(fontsize=8)
    save(fig2, "FS2_susceptibility.png", "Susceptibility of the static order parameter.")
    d.set(xlabel="exit rate β", ylabel="Binder cumulant")
    d.legend(fontsize=8)
    save(fig3, "FS5_binder.png", "Binder cumulant of m.")
    fig, ax = plt.subplots(figsize=(5.5, 4))
    for key, ekey, label in (("beta_half", "e_half", "half point of the order parameter"),
                             ("beta_chi", "e_bchi", "susceptibility peak")):
        y, e = col(w, key), col(w, ekey)
        ax.plot(N, y, "o-", label=label)
        ax.fill_between(N, y - 2 * e, y + 2 * e, alpha=0.25, lw=0)
    ax.axhline(0.2735, color="k", lw=0.8, ls=":", label="β₁ = 0.2735 (Erickson et al.)")
    ax.set(xscale="log", xlabel="system size N (sites)", ylabel="exit rate β")
    ax.legend(fontsize=8)
    save(fig, "FS4_shift.png", "Position of the crossover against size.")


if __name__ == "__main__":
    os.makedirs(FIG, exist_ok=True)
    os.makedirs(COLLECT, exist_ok=True)
    fo1()
    fo2()
    fo3()
    fo4()
    e21()
    with open(os.path.join(o.DATA, "fig_summary_optional.txt"), "w", encoding="utf-8", newline="\n") as f:
        f.write("\n".join(summary) + "\n")
    print(len(summary), "figures")
