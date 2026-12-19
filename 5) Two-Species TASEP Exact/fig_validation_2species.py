"""
fig_validation_2species.py -- validation and presentation figures of the two-species exact stage.

Specification: EXACT_2SPECIES.md, Part G (G.0 figure standard, G.1 validation figures F5-F8,
G.2 presentation figures TE1, TE2, TE4, TE5; TE6 added on request). Uses tasep2_exact.py
of this folder.

Writes
  Ref Figures/EFGM_fig1_ours.pdf    F5  beta = 1 phase diagram (delta, alpha), grid check
  Ref Figures/AHR_fig6_ours.pdf     F6  gaps E1, E2 vs beta, L = 4..11
  Ref Figures/EFGM-L_fig4_ours.pdf  F7  flip time tau(N) from the slowest CP-odd mode
  Ref Figures/EPSZ_fig1_ours.pdf    F8  (a) Binder cumulant of d vs beta, (b) ln[P(0)/P(1)] vs beta
  figures/TE1_exact_profiles_N6_N8.png, TE2_exact_p_n1n2_N6.png, TE4_floquet_n_t_N6_tau30.png,
  figures/TE5_exact_flip_time_N4-12.png
  figures/TE6_exact_binder_crossings_vs_delta.png  finite-size crossing loci beta_x(delta) of
                                    the Binder cumulant, pairs (6,7), (7,8), (8,9)
  data/F5_grid_check_N6.csv, F6_gaps_scan.csv, F7_flip_time.csv, F8_logP0P1_scan.csv,
  data/F8_beta2_crossings.csv, F8_binder_scan.csv, F8_binder_crossings.csv,
  data/TE6_binder_crossings_vs_delta.csv (delta, pair, beta_x; ~6 min on 4 cores),
  data/fig_summary_2species.txt (caption lines)

The scan CSVs are reused when present (so the figures can be redrawn without recomputing);
pass --recompute to rebuild them. The '_check' overlays wait for the crops in Ref Figures/.

Usage: python fig_validation_2species.py [--recompute] [--only F5 F6 ...]
"""

import argparse
import os
import sys
import time

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import matplotlib.patheffects  # noqa: E402
import matplotlib.ticker  # noqa: E402
from scipy.optimize import brentq  # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import tasep2_exact as ex  # noqa: E402

REF_DIR = os.path.join(HERE, "Ref Figures")
FIG_DIR = os.path.join(HERE, "figures")
DATA_DIR = ex.DATA_DIR
SCRIPT = "fig_validation_2species.py"

PRES_EXT = "png"                                    # presentation figures: raster, for Overleaf
PRES_DPI = 300
PRES_RC = {"font.size": 10, "axes.labelsize": 10, "xtick.labelsize": 9, "ytick.labelsize": 9,
           "legend.fontsize": 8, "legend.frameon": False,
           "xtick.direction": "in", "ytick.direction": "in", "xtick.top": True,
           "ytick.right": True, "xtick.minor.visible": True, "ytick.minor.visible": True,
           "xtick.major.size": 5, "ytick.major.size": 5, "xtick.minor.size": 2.5,
           "ytick.minor.size": 2.5}
BETA0 = 0.275                                       # working point of the article
SUMMARY = []                                        # caption lines -> data/fig_summary_2species.txt
RECOMPUTE = False


def caption(file, text):
    print(f"caption {file}: {text}")
    SUMMARY.append(f"caption {file}: {text}")


def save(fig, path, dpi=PRES_DPI):
    os.makedirs(os.path.dirname(path), exist_ok=True)
    fig.savefig(path, dpi=dpi, bbox_inches="tight")
    plt.close(fig)
    print(f"wrote {path}")


def read_csv(path):
    """Columns of one of our CSVs ('#' header lines, then a name row) as float arrays."""
    with open(path) as f:
        lines = [ln for ln in f if not ln.startswith("#")]
    names = lines[0].strip().split(",")
    rows = [ln.strip().split(",") for ln in lines[1:] if ln.strip()]
    return {n: np.array([float(r[k]) for r in rows]) for k, n in enumerate(names)}


def cached(path, header, names, compute):
    """Read the CSV at path if it exists (and not --recompute); else compute columns and write."""
    if os.path.exists(path) and not RECOMPUTE:
        data = read_csv(path)
        print(f"read {path}")
        return {n: data[n] for n in names}
    t0 = time.perf_counter()
    cols = compute()
    ex.write_csv(path, [f"script: {SCRIPT}"] + header
                 + [f"compute time = {time.perf_counter() - t0:.1f} s"], names, cols)
    print(f"wrote {path}")
    return {n: np.asarray(c, dtype=float) for n, c in zip(names, cols)}


def shades(n, lo=0.0, hi=0.85):
    """n viridis colours from dark to light (never jet)."""
    return [plt.cm.viridis(x) for x in np.linspace(lo, hi, n)]


# ---- F5: [EFGM] Fig. 1, beta = 1 phase diagram ------------------------------------------

E5_POINTS = [(1.0, 1.0), (2.0, 1.0), (0.6, 0.7), (1.0, 1.5)]      # (alpha, delta) of test E5


def data_F5(N=6):
    """Grid uniform in the axes of [EFGM] Fig. 1: delta on x, delta/alpha on y."""
    deltas = sorted(set(np.round(np.arange(0.25, 3.001, 0.25), 2)) | {1.99, 2.01})
    ratios = np.round(np.arange(0.25, 4.001, 0.25), 2)                 # y = delta/alpha
    pts = [(d / y, d) for d in deltas for y in ratios] + E5_POINTS

    def compute():
        A, D, Jd, Jm, rel = [], [], [], [], []
        for a, d in pts:
            S = ex.solve(N, ex.Rates(a, a, 1.0, 1.0, d, 1.0, 1.0))
            J_mp = ex.J_matrix_product(N, a, d)
            A.append(a); D.append(d); Jd.append(S["J1"]); Jm.append(J_mp)
            rel.append(abs(S["J1"] - J_mp) / J_mp)
        return [A, D, Jd, Jm, rel]

    return cached(os.path.join(DATA_DIR, f"F5_grid_check_N{N}.csv"),
                  [f"N = {N}, beta1 = beta2 = 1, alpha1 = alpha2 = alpha, gamma1 = gamma2 = 1",
                   "grid uniform in (delta, delta/alpha), the axes of EFGM Fig. 1",
                   "J_direct: B.3 power iteration; J_mp: A.1 matrix product delta Z_{N-1}/Z_N"],
                  ["alpha", "delta", "J_direct", "J_mp", "rel_diff"], compute)


def figure_F5(N=6):
    g = data_F5(N)
    q = np.linspace(0, 2, 400)
    y = g["delta"] / g["alpha"]
    name = "EFGM_fig1_ours.pdf"
    with plt.rc_context(PRES_RC):
        fig, ax = plt.subplots(figsize=(5.0, 4.0))
        ax.plot(q, (q - 2) ** 2, "k-", lw=1.3)                 # delta/alpha = (delta - 2)^2
        ax.plot([2, 3], [0, 0], "k-", lw=4, solid_capstyle="butt", clip_on=False)  # shocks
        is_e5 = np.zeros(len(y), bool)
        is_e5[-len(E5_POINTS):] = True
        ax.plot(g["delta"][~is_e5], y[~is_e5], ".", color="0.45", ms=3.5)
        ax.plot(g["delta"][is_e5], y[is_e5], "o", color=plt.cm.viridis(0.3), ms=6)
        ax.text(0.45, 0.6, "power law", ha="center", va="center")
        ax.text(1.9, 2.6, "exponential", ha="center", va="center")
        ax.set(xlim=(0, 3), ylim=(0, 4), xlabel=r"swap rate $\delta$",
               ylabel=r"$\delta/\alpha$")
        save(fig, os.path.join(REF_DIR, name))
    worst = np.max(g["rel_diff"])
    caption(name, f"cf. Evans, Foster, Godreche & Mukamel (J. Stat. Phys. 1995) Fig. 1: phase "
            f"diagram of the bridge model at beta1 = beta2 = 1, swap rate delta (their q) on x, "
            f"delta/alpha (their q/alpha) on y. Line: delta/alpha = (delta - 2)^2, delta <= 2, "
            f"from (0, 4) through (1, 1) to (2, 0); power-law phase below it, exponential phase "
            f"above it and for all delta > 2. Bold line along the bottom edge, delta > 2: line "
            f"of shock configurations (alpha -> infinity, i.e. delta/alpha = 0). Dots: "
            f"{len(y) - len(E5_POINTS)} grid points uniform in (delta, delta/alpha) "
            f"(delta = 0.25..3 plus 1.99, 2.01; delta/alpha = 0.25..4, so alpha = "
            f"{np.min(g['alpha']):.4g}..{np.max(g['alpha']):.4g}), N = {N}, each a direct "
            f"master-equation solve compared with the matrix product of A.1; filled circles: "
            f"the four E5 benchmark points. Worst relative difference {worst:.1e} (round-off)")


# ---- F6: [AHR] Fig. 6, gaps vs beta -----------------------------------------------------

def bst_table(values, h, omega):
    """Bulirsch-Stoer extrapolation of values(h) to h -> 0 [Henkel & Schuetz, J. Phys. A 21,
    2617 (1988)], the method of [AHR]. Rational recursion, T_{-1} = 0, T_0 = values:
      T_m(n) = T_{m-1}(n+1) + D / ( (h_n/h_{n+m})^omega [1 - D/(T_{m-1}(n+1) - T_{m-2}(n+1))] - 1 ),
      D = T_{m-1}(n+1) - T_{m-1}(n).  Returns the columns T_0 .. T_M; T_M[0] is the estimate.
    """
    cols = [np.zeros(len(values) + 1), np.asarray(values, dtype=float)]
    for m in range(1, len(values)):
        prev, prev2 = cols[-1], cols[-2]
        new_col = []
        for n in range(len(prev) - 1):
            D = prev[n + 1] - prev[n]
            denom = (h[n] / h[n + m]) ** omega * (1 - D / (prev[n + 1] - prev2[n + 1])) - 1
            new_col.append(prev[n + 1] + D / denom)
        cols.append(np.array(new_col))
    return cols[1:]


def bst(values, h, omegas=np.linspace(0.2, 3.0, 281)):
    """BST estimate with omega chosen to minimise the spread |T_{M-1}(1) - T_{M-1}(0)| of the
    last column that has two entries. Returns (estimate, omega, spread)."""
    best = None
    for w in omegas:
        try:
            with np.errstate(all="raise"):
                cols = bst_table(values, h, w)
        except FloatingPointError:
            continue
        spread = abs(cols[-2][1] - cols[-2][0])
        if best is None or spread < best[2]:
            best = (float(cols[-1][0]), float(w), float(spread))
    return best


def check_bst():
    """BST must recover the limit 2 of 2 + 0.7 h - 1.3 h^2 + 0.4 h^3 (h = 1/n, n = 4..10)."""
    h = 1.0 / np.arange(4, 11)
    est = bst(2 + 0.7 * h - 1.3 * h ** 2 + 0.4 * h ** 3, h)[0]
    assert abs(est - 2) < 1e-9, f"BST self-check failed: {est}"


def z_bst(g, beta):
    """Dynamic exponent from E1(L) at one beta: local z_L = ln[E1(L)/E1(L+1)] / ln[(L+1)/L],
    extrapolated by BST in h = 1/(L + 1/2) (midpoint of the pair)."""
    m = np.isclose(g["beta"], beta)
    L, E1 = g["L"][m], g["E1"][m]
    z = -np.log(E1[1:] / E1[:-1]) / np.log(L[1:] / L[:-1])
    return z, bst(z, 1.0 / (L[:-1] + 0.5)), bst(z, 1.0 / L[:-1])

F6_BETAS = np.linspace(0.26, 0.30, 17)              # step 0.0025, contains beta_crit = 0.275
F6_L = list(range(4, 12))


def data_F6():
    def compute():
        L_col, b_col, E1, E2 = [], [], [], []
        for L in F6_L:
            for b in F6_BETAS:
                e1, e2, _ = ex.gaps(ex.build_generator(L, ex.article_rates(b, b)))
                L_col.append(L); b_col.append(float(b)); E1.append(e1); E2.append(e2)
            print(f"  F6 L = {L} done", flush=True)
        return [L_col, b_col, E1, E2]

    return cached(os.path.join(DATA_DIR, "F6_gaps_scan.csv"),
                  ["alpha1 = alpha2 = delta = gamma1 = gamma2 = 1, beta1 = beta2 = beta",
                   "method: B.6 uniformisation + eigs(k = 4, LM), lambda = Omega (mu - 1)"],
                  ["L", "beta", "E1", "E2"], compute)


F6X_BETAS = np.round(np.arange(0.01, 0.6001, 0.01), 3)   # AHR Fig. 6 range, step 0.01
AHR_ERR = 0.0003                                          # AHR's quoted error of E_inf


def data_F6_wide():
    def compute():
        L_col, b_col, E1, E2 = [], [], [], []
        for L in F6_L:
            t0 = time.perf_counter()
            for b in F6X_BETAS:
                e1, e2, _ = ex.gaps(ex.build_generator(L, ex.article_rates(b, b)))
                L_col.append(L); b_col.append(float(b)); E1.append(e1); E2.append(e2)
            print(f"  F6 wide L = {L}: {time.perf_counter() - t0:.1f} s", flush=True)
        return [L_col, b_col, E1, E2]

    return cached(os.path.join(DATA_DIR, "F6_gaps_wide_scan.csv"),
                  ["alpha1 = alpha2 = delta = gamma1 = gamma2 = 1, beta1 = beta2 = beta",
                   "method: B.6 uniformisation + eigs(k = 4, LM), lambda = Omega (mu - 1)"],
                  ["L", "beta", "E1", "E2"], compute)


def e_inf(g):
    """E_inf(beta) of E1 and E2: BST extrapolation of E_k(L), L = 4..11, in h = 1/L, with
    omega chosen by minimal spread (the z machinery). Returns columns for a CSV."""
    rows = {"beta": [], "E1_inf": [], "E1_omega": [], "E1_spread": [],
            "E2_inf": [], "E2_omega": [], "E2_spread": []}
    for b in np.unique(g["beta"]):
        m = np.isclose(g["beta"], b)
        L = g["L"][m]
        rows["beta"].append(b)
        for k in ("E1", "E2"):
            est = bst(g[k][m], 1.0 / L) or (np.nan, np.nan, np.nan)
            rows[f"{k}_inf"].append(est[0]); rows[f"{k}_omega"].append(est[1])
            rows[f"{k}_spread"].append(est[2])
    return rows


def figure_F6():
    check_bst()
    gw = data_F6_wide()
    names = ["beta", "E1_inf", "E1_omega", "E1_spread", "E2_inf", "E2_omega", "E2_spread"]
    ei = cached(os.path.join(DATA_DIR, "F6_Einf.csv"),
                ["E_inf(beta): BST extrapolation in h = 1/L of E1(L), E2(L), L = 4..11, from "
                 "F6_gaps_wide_scan.csv; omega in 0.2..3.0 minimising the spread of the last "
                 "two-entry column"], names, lambda: [e_inf(gw)[n] for n in names])
    name = "AHR_fig6_ours.pdf"
    c1, c2 = plt.cm.viridis(0.25), plt.cm.viridis(0.6)
    with plt.rc_context(PRES_RC):
        fig, ax = plt.subplots(figsize=(5.0, 3.8))
        ax.axhspan(-AHR_ERR, AHR_ERR, color="0.9", lw=0, zorder=0)
        ax.axhline(0, color="0.6", lw=0.7, ls=":", zorder=1)
        ax.plot(ei["beta"], ei["E1_inf"], "D", color=c1, mfc="none", ms=4.5, mew=0.9,
                label=r"$E_1$")
        ax.plot(ei["beta"], ei["E2_inf"], "+", color=c2, ms=6, mew=1.0, label=r"$E_2$")
        ax.legend(loc="upper left")
        ax.set(xlim=(0, 0.6), ylim=(-0.0005, 0.0025), xlabel=r"exit rate $\beta$",
               ylabel=r"extrapolated gap $E_\infty$ (hop rate)")
        ax.ticklabel_format(axis="y", style="plain")
        save(fig, os.path.join(REF_DIR, name))
    b, e1, e2 = ei["beta"], ei["E1_inf"], ei["E2_inf"]
    out1 = int(np.sum((e1 < -0.0005) | (e1 > 0.0025)))
    out2 = int(np.sum((e2 < -0.0005) | (e2 > 0.0025) | np.isnan(e2)))
    low = b < BETA0 - 0.005
    nbr = np.array([np.median(np.delete(e1[max(i - 2, 0):i + 3], min(i, 2)))
                    for i in range(len(e1))])                 # median of the 4 neighbours
    jump = (b > BETA0) & (np.abs(e1 - nbr) > 0.0005)
    m06 = np.isclose(gw["beta"], 0.6)
    e1L4, e1L11 = (float(gw["E1"][m06 & (gw["L"] == L)][0]) for L in (4, 11))
    g = data_F6()
    zs = {b: z_bst(g, b) for b in (BETA0 - 0.0025, BETA0, BETA0 + 0.0025)}
    z_loc, (z0, w0, sp0), (z1, _, _) = zs[BETA0]
    dz = (zs[BETA0 + 0.0025][1][0] - zs[BETA0 - 0.0025][1][0]) / 0.005    # dz/dbeta
    caption(name, "cf. Arndt, Heinzel & Rittenberg (J. Stat. Phys. 1998) Fig. 6: gaps of "
            "the generator extrapolated to L -> infinity, E_inf, vs beta at alpha = delta = 1, "
            "beta = 0.01..0.60 in steps of 0.01. E1: open diamonds, E2: plus signs. Each point "
            "is the Bulirsch-Stoer (BST) extrapolation in h = 1/L of the exact gaps at L = 4..11 "
            "(B.6), omega chosen by minimal spread (data/F6_Einf.csv). Shaded band: +-0.0003, "
            "AHR's quoted error, around zero. Below beta_crit E1_inf lies in "
            f"{np.nanmin(e1[low]):.5f}..{np.nanmax(e1[low]):.5f}, "
            f"{int(np.sum(np.abs(e1[low]) <= AHR_ERR))} of {int(np.sum(low))} points inside "
            "+-0.0003: zero within about the quoted error (small negative values are a "
            "legitimate extrapolation outcome). It rises above beta_crit. Isolated outliers, more "
            "than 0.0005 from the median of their four neighbours, at beta = "
            + ", ".join(f"{v:.2f} (omega = {w:.2f})"
                        for v, w in zip(b[jump], ei["E1_omega"][jump]))
            + ": the minimal-spread choice of omega jumps there. Above beta ~ 0.5 our E1_inf "
            f"peaks near {np.nanmax(e1[(b >= 0.48) & ~jump]):.4f} and falls to "
            f"{e1[np.isclose(b, 0.6)][0]:.4f} at beta = 0.6, while AHR's plateaus at 0.0025 "
            "through 0.5..0.6. The BST fit degrades there: the finite-size gaps are large "
            f"({e1L11:.3f} at L = 11, {e1L4:.3f} at L = 4, beta = 0.6), 10-100 times E_inf and "
            "still falling steeply with L, so E_inf is a small remainder of a long extrapolation. "
            "omega is NOT tuned to improve this region; the content of the figure is E1 -> 0 "
            "below beta_crit. Points outside the frame: "
            f"{out1} of E1, {out2} of E2 (E2 scatters, as in AHR). Dynamic exponent at "
            "beta_crit = 0.275 by BST extrapolation of the pair "
            "estimates z_L = ln[E1(L)/E1(L+1)]/ln[(L+1)/L] (data/F6_gaps_scan.csv), "
            f"L = 4..11, as AHR do: z = {z0:.3f} (h = 1/(L+1/2), omega = {w0:.2f}; "
            f"{z1:.3f} with h = 1/L). AHR give beta_crit = 0.275(1) to three digits only; "
            f"dz/dbeta = {dz:.1f} here, so +-0.001 in beta_crit moves z by "
            f"+-{abs(dz) * 0.001:.3f} (z = {zs[BETA0 - 0.0025][1][0]:.3f} at beta = 0.2725, "
            f"{zs[BETA0 + 0.0025][1][0]:.3f} at 0.2775). Consistent with AHR's z = 2.0 +- 0.1. "
            "The unextrapolated local slopes ("
            + ", ".join(f"{v:.2f}" for v in z_loc)
            + ") are a much cruder estimator than AHR's and are not to be compared with z "
            "directly")


# ---- F7: [EFGM-L] Fig. 4, flip time vs N -------------------------------------------------

F7_BETA = 0.15
F7_N = list(range(4, 13))
# [EFGM-L] Fig. 4, digitised from Ref Figures/EFGM-L_fig4.png (dot centres; axes calibrated on
# the tick labels; 1 px = 0.013 in log10 t). Their axis label log(t) is DECIMAL: 10**1.696 = 49.7
# at N = 5 against our 49.55 (natural log would give 5.5 and a slope of 0.11, not 0.26).
EFGM_L_FIG4 = {5: 1.696, 10: 2.256, 20: 2.944, 40: 3.862, 80: 5.247, 160: 7.829}   # N: log10 t


def data_F7():
    def compute():
        N_col, rate, tau, parity_e1 = [], [], [], []
        for N in F7_N:
            r_odd, modes = ex.slowest_odd_rate(ex.build_generator(N, ex.article_rates(F7_BETA,
                                                                                    F7_BETA)), N)
            N_col.append(N); rate.append(r_odd); tau.append(1.0 / r_odd)
            parity_e1.append(1 if modes[1][1] == "odd" else 0)
            print(f"  F7 N = {N}: odd rate {r_odd:.9f}, slowest mode {modes[1][1]}", flush=True)
        return [N_col, rate, tau, parity_e1]

    return cached(os.path.join(DATA_DIR, "F7_flip_time.csv"),
                  [f"alpha1 = alpha2 = delta = gamma1 = gamma2 = 1, beta1 = beta2 = {F7_BETA!r} "
                   "(assumed: the rates of EFGM-L Fig. 3)",
                   "method: B.6 with k = 6; parity of each eigenvector v from max|v -+ v o S|; "
                   "tau_flip = 1 / slowest CP-odd rate",
                   "slowest_is_odd = 1 if the slowest non-zero mode is CP-odd"],
                  ["N", "odd_rate", "tau_flip", "slowest_is_odd"], compute)


def figure_F7():
    g = data_F7()
    name = "EFGM-L_fig4_ours.pdf"
    with plt.rc_context(PRES_RC):
        fig, ax = plt.subplots(figsize=(4.5, 3.6))
        ax.semilogy(g["N"], g["tau_flip"], "o", color=plt.cm.viridis(0.3), ms=6)
        ax.set(xlim=(3, 13), xlabel="system size $N$",
               ylabel=r"flip time $\tau_{\mathrm{flip}}$ (1/hop rate)")
        save(fig, os.path.join(REF_DIR, name))
    lnt = np.log(g["tau_flip"])
    slopes = np.diff(lnt) / np.diff(g["N"])
    odd = "all" if np.all(g["slowest_is_odd"] == 1) else "not all"
    t5, t10 = (float(g["tau_flip"][g["N"] == n][0]) for n in (5, 10))
    ours = np.log(t10 / t5) / 5
    theirs = (EFGM_L_FIG4[10] - EFGM_L_FIG4[5]) * np.log(10) / 5
    caption(name, "cf. Evans, Foster, Godreche & Mukamel (PRL 1995) Fig. 4: flip time tau_flip "
            "= 1/(slowest CP-odd relaxation rate) of the exact generator vs N, N = "
            f"{int(g['N'][0])}..{int(g['N'][-1])}. Rates ASSUMED alpha = delta = 1, beta = "
            f"{F7_BETA} (those of their Fig. 3; the Fig. 4 caption does not restate them). "
            f"The slowest non-zero mode is CP-odd at {odd} N. tau_flip = "
            + ", ".join(f"{t:.3f} (N = {int(n)})" for n, t in zip(g["N"], g["tau_flip"]))
            + ". Their Fig. 4 plots log10 t (linear, 0..8) against N (0..160) from Monte Carlo; "
            f"digitised, it gives tau = {10 ** EFGM_L_FIG4[5]:.1f} at N = 5 and "
            f"{10 ** EFGM_L_FIG4[10]:.0f} at N = 10 (+-3 % reading error), against our {t5:.2f} "
            f"and {t10:.1f}: the same values in the same time unit, no offset. The decimal "
            "reading is fixed by EFGM-L's own data, independently of ours: their Fig. 3 "
            "(N = 80, beta = 0.15) shows about four flips in 2e6 sweeps, so tau(80) ~ 5e5, and "
            f"their Fig. 4 point at N = 80 sits at {EFGM_L_FIG4[80]:.2f}: as log10 that is "
            f"{10 ** EFGM_L_FIG4[80]:.1e}, the same order; as ln it would be "
            f"{np.exp(EFGM_L_FIG4[80]):.0f}, three orders below their Fig. 3. F7 is therefore "
            "an absolute reproduction of tau(N), not only a slope match. Slope "
            f"d ln tau / dN over N = 5..10: theirs {theirs:.3f}, ours {ours:.4f}. Local slope "
            f"falls from {slopes[0]:.2f} (N = 4->5) to {slopes[-1]:.2f} (N = 11->12): growth "
            "slower than a pure exponential, as EFGM-L report (\"maybe like exp(a N^gamma), "
            "gamma < 1\") and attribute to finite size")


# ---- F8: [EPSZ] Fig. 1 extended downwards -----------------------------------------------

F8_N = list(range(4, 13))
F8_BETAS = [0.15, 0.16, 0.17, 0.18, 0.2, 0.225, 0.25, 0.275, 0.3, 0.35, 0.4, 0.5, 0.6, 0.75, 0.9]


def lnP0P1(N, b):
    P = ex.steady_state(ex.build_generator(N, ex.article_rates(b, b)))[0]
    return ex.log_P0_over_P1(P, N)


def data_F8():
    def compute_scan():
        N_col, b_col, f = [], [], []
        for N in F8_N:
            t0 = time.perf_counter()
            for b in F8_BETAS:
                N_col.append(N); b_col.append(b); f.append(lnP0P1(N, b))
            print(f"  F8 scan N = {N}: {time.perf_counter() - t0:.1f} s", flush=True)
        return [N_col, b_col, f]

    scan = cached(os.path.join(DATA_DIR, "F8_logP0P1_scan.csv"),
                  ["alpha1 = alpha2 = delta = gamma1 = gamma2 = 1, beta1 = beta2 = beta",
                   "f = ln[P(d=0)/P(d=1)], d = n1 - n2 (F.2); > 0 single well, < 0 double well",
                   "method: B.3 power iteration (tail rule), cold start"],
                  ["N", "beta", "f"], compute_scan)

    def compute_roots():
        N_col, b2 = [], []
        for N in F8_N:
            m = scan["N"] == N
            b, f = scan["beta"][m], scan["f"][m]
            k = np.where(np.sign(f[:-1]) != np.sign(f[1:]))[0]
            if k.size == 0:
                continue                                     # no sign change in the scan range
            root = brentq(lambda x: lnP0P1(N, x), b[k[0]], b[k[0] + 1], xtol=1e-5)
            N_col.append(N); b2.append(root)
            print(f"  F8 N = {N}: beta_2 = {root:.5f}", flush=True)
        return [N_col, b2]

    roots = cached(os.path.join(DATA_DIR, "F8_beta2_crossings.csv"),
                   ["beta_2(N): root of ln[P(0)/P(1)] in beta (brentq, xtol 1e-5) inside the "
                    "first sign change of the scan; sizes without a sign change are omitted"],
                   ["N", "beta2"], compute_roots)
    return scan, roots


# Binder cumulant of d (spec G.1, F8 panel a): parity-free, unlike ln[P(0)/P(1)]
F8B_N = list(range(4, 11))                                   # N <= 10 (spec)
F8B_BETAS = list(np.round(np.arange(0.15, 0.4001, 0.01), 3))  # all crossings lie in 0.20..0.27


def binder(N, b):
    """U = 1 - <d^4> / (3 <d^2>^2) of d = n1 - n2 in the steady state at beta1 = beta2 = b."""
    P = ex.steady_state(ex.build_generator(N, ex.article_rates(b, b)))[0]
    Pd = ex.p_difference(P, N)
    d = np.array(list(Pd), dtype=float)
    p = np.array(list(Pd.values()))
    return 1.0 - (p * d ** 4).sum() / (3.0 * (p * d ** 2).sum() ** 2)


def data_F8_binder():
    def compute_scan():
        N_col, b_col, u = [], [], []
        for N in F8B_N:
            t0 = time.perf_counter()
            for b in F8B_BETAS:
                N_col.append(N); b_col.append(b); u.append(binder(N, b))
            print(f"  F8 Binder scan N = {N}: {time.perf_counter() - t0:.1f} s", flush=True)
        return [N_col, b_col, u]

    scan = cached(os.path.join(DATA_DIR, "F8_binder_scan.csv"),
                  ["alpha1 = alpha2 = delta = gamma1 = gamma2 = 1, beta1 = beta2 = beta",
                   "U = 1 - <d^4>/(3<d^2>^2), d = n1 - n2; "
                   "2/3 for two sharp peaks, 0 for a Gaussian",
                   "method: B.3 power iteration (tail rule), cold start"],
                  ["N", "beta", "U"], compute_scan)

    def compute_crossings():
        Na, bx = [], []
        for N in F8B_N[:-1]:
            ma, mb = scan["N"] == N, scan["N"] == N + 1
            b, g = scan["beta"][ma], scan["U"][ma] - scan["U"][mb]
            for k in np.where(np.sign(g[:-1]) != np.sign(g[1:]))[0]:
                root = brentq(lambda x: binder(N, x) - binder(N + 1, x), b[k], b[k + 1],
                              xtol=1e-6)
                Na.append(N); bx.append(root)
                print(f"  F8 U_{N} = U_{N + 1} at beta = {root:.5f}", flush=True)
        return [Na, bx]

    cross = cached(os.path.join(DATA_DIR, "F8_binder_crossings.csv"),
                   ["pairwise crossings U_N(beta) = U_{N+1}(beta) (brentq, xtol 1e-6) inside each "
                    "sign change of U_N - U_{N+1} on the scan grid; column N is the smaller size"],
                   ["N", "beta_x"], compute_crossings)
    return scan, cross


def log_beta_axis(ax):
    ax.set(xscale="log", xlim=(0.15, 0.9), xlabel=r"exit rate $\beta$")
    ax.set_xticks([0.15, 0.2, 0.3, 0.5, 0.9])
    ax.xaxis.set_major_formatter(matplotlib.ticker.FormatStrFormatter("%g"))
    ax.xaxis.set_minor_formatter(matplotlib.ticker.NullFormatter())


def figure_F8():
    scan, roots = data_F8()
    bscan, cross = data_F8_binder()
    cols = shades(len(F8_N))
    colour = dict(zip(F8_N, cols))                           # same colour for N in both panels
    name = "EPSZ_fig1_ours.pdf"
    Nr = np.atleast_1d(roots["N"]).astype(int)
    b2 = np.atleast_1d(roots["beta2"])
    Nx = np.atleast_1d(cross["N"]).astype(int)
    bx = np.atleast_1d(cross["beta_x"])
    with plt.rc_context(PRES_RC):
        fig, (a, b) = plt.subplots(1, 2, figsize=(8.0, 3.4))
        for N in F8B_N:                                      # (a) Binder cumulant, parity-free
            m = bscan["N"] == N
            a.plot(bscan["beta"][m], bscan["U"][m], "-", color=colour[N], lw=1.0, label=f"{N}")
        for N, x in zip(Nx, bx):                             # crossings U_N = U_{N+1}
            m = bscan["N"] == N
            a.plot(x, np.interp(x, bscan["beta"][m], bscan["U"][m]), "o", color="k", ms=3.5,
                   zorder=5)
        a.axvline(BETA0, color="0.6", lw=0.7, zorder=0)
        a.legend(title="$N$", ncol=2, loc="lower left", title_fontsize=8)
        a.set(xlim=(0.15, 0.40), ylim=(0.15, 0.48), xlabel=r"exit rate $\beta$",
              ylabel=r"Binder cumulant $U$")
        b.axhline(0, color="0.6", lw=0.7, zorder=0)          # (b) ln[P(0)/P(1)]: parity artefact
        for N in F8_N:                                       # even N thick, odd N thin
            m = scan["N"] == N
            b.plot(scan["beta"][m], scan["f"][m], "-", color=colour[N],
                   lw=1.4 if N % 2 == 0 else 0.6, label=f"{N}")
        b.legend(title="$N$", ncol=3, loc="lower right", title_fontsize=8)
        log_beta_axis(b)
        b.set(ylim=(-0.32, 0.42), ylabel=r"$\ln[P(d{=}0)/P(d{=}1)]$")
        for ax, lab in ((a, "(a)"), (b, "(b)")):
            ax.set_title(lab, loc="left")
        fig.tight_layout()
        save(fig, os.path.join(REF_DIR, name))
    caption(name, "extends Erickson, Pruessner, Schmittmann & Zia (J. Phys. A 2005) Fig. 1 "
            "downwards; an open question, agreement is not expected. alpha = delta = 1, "
            "beta1 = beta2 = beta, d = n1 - n2; colours dark to light with N, the same N has the "
            "same colour in both panels. (a) Binder cumulant U = 1 - <d^4>/(3<d^2>^2) vs beta "
            "(linear, 0.15..0.40), N = 4..10; black dots: pairwise crossings U_N = U_{N+1}; thin "
            "vertical line: beta_crit = 0.275 (AHR). U is built from whole moments of d and has "
            "no even-odd effect. Crossings: "
            + ", ".join(f"{v:.4f} ({n}-{n + 1})" for n, v in zip(Nx, bx))
            + " (none for 4-5 and 5-6 in this range); they rise monotonically towards AHR's "
            "beta_crit = 0.275(1) using lattices of at most ten sites. Four crossings do not fix "
            "the limit, so no extrapolated value is quoted. (b) [AHR] order parameter "
            "f = ln[P(0)/P(1)] vs beta (log, 0.15..0.9), N = 4..12, even N thick, odd N thin; "
            "f > 0: single well, f < 0: double well. Sign changes at "
            + ", ".join(f"{v:.4f} (N = {n})" for n, v in zip(Nr, b2))
            + "; none for N = 4..8 (f > 0 throughout for even N, f < 0 for odd N). This is a "
            "parity artefact, not a crossover: the full sector n1 + n2 = N carries a large share "
            "of the probability (39 % at N = 5 down to 13 % at N = 10, beta = 0.275) and lies "
            "entirely in the parity class d = N mod 2, so f alternates in sign with N. It shows "
            "why the obvious order parameter fails at these sizes. The EPSZ fit (L >= 500) is "
            "not extrapolated")


# ---- TE6: finite-size crossing loci beta_x(delta) of the Binder cumulant ----------------

TE6_N = (6, 7, 8)                                            # pairs (N, N+1): (6,7), (7,8), (8,9)
TE6_DELTAS = list(np.round(np.arange(0.3, 3.0001, 0.1), 2))
TE6_BETAS = list(np.round(np.arange(0.05, 0.4001, 0.01), 3))  # B.3 refuses below beta ~ 0.05
TE6_XTOL = 1e-7
AHR_BETA, AHR_BETA_ERR = 0.275, 0.001                        # [AHR] beta_crit at delta = 1
TE6_CHECK = {                                                # the user's independent values
    0.4: (0.0771, 0.0941, 0.1069), 0.6: (0.1252, 0.1504, 0.1686), 0.8: (0.1687, 0.1993, 0.2205),
    1.0: (0.2011, 0.2333, 0.2544), 1.3: (0.2288, 0.2589, 0.2770), 1.6: (0.2407, 0.2674, 0.2826),
    2.0: (0.2458, 0.2691, 0.2818), 2.5: (0.2462, 0.2670, 0.2782), 3.0: (0.2448, 0.2642, 0.2749)}


def binder_delta(N, b, delta):
    """Binder cumulant of d at alpha = gamma = 1, beta1 = beta2 = b and swap rate delta.

    B.3 power iteration; where B.3 refuses (too stiff, at small beta) the sparse LU solve of
    B.3 is used instead, so no point is lost. Returns (U, 1 if LU was used else 0).
    """
    L = ex.build_generator(N, ex.article_rates(b, b, delta=delta))
    try:
        P, lu = ex.steady_state(L)[0], 0
    except RuntimeError:
        P, lu = ex.steady_state_lu(L), 1
    Pd = ex.p_difference(P, N)
    d = np.array(list(Pd), dtype=float)
    p = np.array(list(Pd.values()))
    return 1.0 - (p * d ** 4).sum() / (3.0 * (p * d ** 2).sum() ** 2), lu


def te6_one_delta(delta):
    """Crossings U_N = U_{N+1} at one delta: scan TE6_BETAS, brentq inside each sign change."""
    n_lu = [0]

    def U(N, b):
        u, lu = binder_delta(N, b, delta)
        n_lu[0] += lu
        return u

    b = np.array(TE6_BETAS)
    scan = {N: np.array([U(N, x) for x in b]) for N in range(TE6_N[0], TE6_N[-1] + 2)}
    rows = []
    for N in TE6_N:
        g = scan[N] - scan[N + 1]
        for k in np.where(np.sign(g[:-1]) != np.sign(g[1:]))[0]:
            root = brentq(lambda x: U(N, x) - U(N + 1, x), b[k], b[k + 1], xtol=TE6_XTOL)
            rows.append((delta, f"{N}-{N + 1}", root))
    return rows, n_lu[0]


def data_TE6():
    path = os.path.join(DATA_DIR, "TE6_binder_crossings_vs_delta.csv")
    if os.path.exists(path) and not RECOMPUTE:
        print(f"read {path}")
        with open(path) as f:
            lines = [ln.strip().split(",") for ln in f if not ln.startswith("#")][1:]
        return [(float(a), p, float(x)) for a, p, x in lines if p]
    t0 = time.perf_counter()
    from concurrent.futures import ProcessPoolExecutor
    with ProcessPoolExecutor(max_workers=max(1, (os.cpu_count() or 2))) as pool:
        out = list(pool.map(te6_one_delta, TE6_DELTAS))
    rows = [r for rs, _ in out for r in rs]
    n_lu = sum(n for _, n in out)
    ex.write_csv(path, [f"script: {SCRIPT}",
                        "alpha1 = alpha2 = gamma1 = gamma2 = 1, beta1 = beta2 = beta, "
                        "swap rate delta = column delta",
                        "beta_x: crossing U_N(beta) = U_{N+1}(beta) of the Binder cumulant "
                        "U = 1 - <d^4>/(3<d^2>^2), d = n1 - n2; pair = N-(N+1)",
                        f"method: U on the grid beta = {TE6_BETAS[0]}..{TE6_BETAS[-1]} step 0.01, "
                        f"brentq (xtol {TE6_XTOL:g}) inside each sign change of U_N - U_{{N+1}}; "
                        "B.3 power iteration, sparse LU where B.3 refuses "
                        f"({n_lu} of the solves)",
                        f"compute time = {time.perf_counter() - t0:.1f} s"],
                 ["delta", "pair", "beta_x"], [[r[0] for r in rows], [r[1] for r in rows],
                                               [r[2] for r in rows]])
    print(f"wrote {path} (LU fallbacks: {n_lu})")
    return rows



BEAMER_RC = dict(PRES_RC, **{"axes.labelsize": 11, "xtick.labelsize": 10, "ytick.labelsize": 10,
                             "legend.fontsize": 9})        # full-width slide: one step larger
BEAMER_SIZE = (6.4, 3.6)                                     # one panel, full frame width


def te6_extrapolations(bx):
    """Three extrapolations of the delta = 1 crossings (pairs 6-7, 7-8, 8-9) to N -> inf.

    Returns {name: value} for: linear in 1/N (N = smaller size of the pair, and the larger),
    a geometric tail of the increments, and beta_c - a N^-w (both labellings).
    """
    import warnings
    from scipy.optimize import OptimizeWarning, curve_fit
    out = {}
    for lab, N in (("small", np.array(TE6_N, float)), ("large", np.array(TE6_N, float) + 1)):
        out[f"lin_{lab}"] = np.polyfit(1.0 / N, bx, 1)[1]
        with warnings.catch_warnings():                      # 3 points, 3 parameters:
            warnings.simplefilter("ignore", OptimizeWarning)  # no covariance, by design
            q, _ = curve_fit(lambda n, b, a, w: b - a * n ** (-w), N, bx, p0=(0.3, 1.0, 1.0),
                             maxfev=20000)
        out[f"pow_{lab}"] = q[0]
    inc = np.diff(bx)
    r = inc[-1] / inc[-2]
    out["geom"] = bx[-1] + inc[-1] * r / (1 - r)
    return out


def figure_TE6():
    rows = data_TE6()
    name = f"TE6_exact_binder_crossings_vs_delta.{PRES_EXT}"
    pairs = [f"{N}-{N + 1}" for N in TE6_N]
    cols = dict(zip(pairs, shades(len(pairs), 0.1, 0.75)))
    marks = dict(zip(pairs, ("o", "s", "^")))
    data = {p: np.array([(d, x) for d, q, x in rows if q == p]) for p in pairs}
    with plt.rc_context(BEAMER_RC):
        fig, ax = plt.subplots(figsize=BEAMER_SIZE)
        big = data[pairs[-1]]                                # largest-N locus: light grey below
        ax.fill_between(big[:, 0], 0.0, big[:, 1], color="0.92", lw=0, zorder=0)
        for p in pairs:
            d, x = data[p][:, 0], data[p][:, 1]
            ax.plot(d, x, "-", marker=marks[p], color=cols[p], lw=1.6, ms=4.0,
                    label=f"$U_{{{p.split('-')[0]}}}=U_{{{p.split('-')[1]}}}$")
        ax.errorbar([1.0], [AHR_BETA], yerr=[AHR_BETA_ERR], fmt="s", ms=6.0, mfc="white",
                    mec="k", mew=1.0, ecolor="k", elinewidth=1.0, capsize=0, zorder=5,
                    label=r"AHR, $L\leq 11$")
        ax.set(xlim=(0.25, 3.05), ylim=(0.0, 0.40),           # both regions shown (phase diagram)
               xlabel=r"swap rate $\delta$ (units of $\gamma$)",
               ylabel=r"crossing $\beta_x$ (units of $\gamma$)")
        ax.legend(loc="lower center", bbox_to_anchor=(0.5, 1.0), ncol=4, columnspacing=1.0,
                  handletextpad=0.4)
        for y, va, txt in ((1.0, "top", "symmetric"), (0.0, "bottom", "symmetry\nbroken")):
            ax.text(1.02, y, txt, transform=ax.transAxes, ha="left", va=va, fontsize=9,
                    color="0.3")                             # outside the frame, right margin
        save(fig, os.path.join(FIG_DIR, name))
    chk = []
    for d, vals in TE6_CHECK.items():
        for p, v in zip(pairs, vals):
            ours = data[p][np.isclose(data[p][:, 0], d), 1][0]
            chk.append(abs(round(ours, 4) - v))
    at1 = np.array([data[p][np.isclose(data[p][:, 0], 1.0), 1][0] for p in pairs])
    e = te6_extrapolations(at1)
    peak = {p: data[p][np.argmax(data[p][:, 1])] for p in pairs}
    caption(name, "exact finite-size crossing loci beta_x(delta) of the Binder cumulant "
            "U = 1 - <d^4>/(3<d^2>^2), d = n1 - n2: beta at which U_N(beta) = U_{N+1}(beta), for "
            "the pairs (6,7), (7,8), (8,9) (dark to light; circles, squares, triangles), vs the "
            "swap rate delta = " + f"{TE6_DELTAS[0]:g}..{TE6_DELTAS[-1]:g} in steps of 0.1 "
            "(markers: every computed delta, joined by straight lines), alpha1 = alpha2 = 1, "
            "beta1 = beta2 = beta, gamma1 = gamma2 = 1. Method: stage 5 master equation; U on "
            f"the grid beta = {TE6_BETAS[0]}..{TE6_BETAS[-1]} in steps of 0.01 (B.3 power "
            "iteration, sparse LU where it refuses as too stiff), brentq "
            f"(xtol {TE6_XTOL:g}) inside each sign change of U_N - U_{{N+1}}; one crossing per "
            "pair and delta. Exact, so no error bars. The y axis runs over 0..0.40, beyond the "
            "data, so that both regions are visible; light grey: the region below the LARGEST-N "
            "locus (8,9) only, a finite-size estimate, not the thermodynamic boundary. Open square: Arndt, Heinzel & Rittenberg "
            f"(J. Stat. Phys. 1998), beta_c = {AHR_BETA}({AHR_BETA_ERR * 1000:.0f}) at delta = "
            "1, extrapolated from energy gaps at L <= 11; its error bar is smaller than the "
            "marker. These are FINITE-SIZE crossing loci, not the phase boundary. Below a "
            "locus U_{N+1} > U_N (the larger system is more bimodal: symmetry broken), above it "
            "U_{N+1} < U_N (symmetric); the right-margin labels, beside their regions, refer "
            "to that. At finite N the steady state is exactly CP-symmetric at every beta "
            "(<n1 - n2> = 0 by the symmetry of EXACT_2SPECIES.md section 0.1): the curves "
            "separate where the distribution of n1 - n2 is single-peaked from where it is "
            "two-peaked; 'symmetry broken' is shorthand for the two-peaked regime, and true "
            "breaking occurs only as N -> infinity. The loci move upward with N at every "
            "delta; at delta = 1 they reach " + ", ".join(f"{v:.4f}" for v in at1)
            + f" for (6,7), (7,8), (8,9), against the published {AHR_BETA}({AHR_BETA_ERR * 1000:.0f}): "
            "converging from below, not converged. Each locus has a shallow maximum, at delta = "
            + ", ".join(f"{peak[p][0]:.1f} ({p})" for p in pairs)
            + ", moving to " + ("smaller" if peak[pairs[-1]][0] < peak[pairs[0]][0] else "larger")
            + " delta as N grows. Extrapolation of the delta = 1 values is "
            f"strongly model-dependent: a fit linear in 1/N gives {e['lin_small']:.2f} "
            f"(N = smaller size of the pair; {e['lin_large']:.2f} with the larger), a geometric "
            f"tail of the increments gives {e['geom']:.3f}, a fit beta_c - a N^-w gives "
            f"{e['pow_large']:.3f} (larger size; {e['pow_small']:.3f} with the smaller). With "
            "three points the power law and the geometric tail pass through them exactly and the "
            "line has one spare degree of freedom, so no form is tested; we quote the spread "
            f"{min(e.values()):.2f} to {max(e.values()):.2f} and no single extrapolated value. "
            "Regression check against an independent computation by the user at delta = "
            + ", ".join(f"{d:g}" for d in TE6_CHECK)
            + f" (27 values, 4 decimals): largest difference {max(chk):.4f}. "
            "Data: data/TE6_binder_crossings_vs_delta.csv")


# ---- TE1, TE2, TE4: presentation figures ------------------------------------------------

def figure_TE1():
    name = f"TE1_exact_profiles_N6_N8.{PRES_EXT}"
    colors = {"rho1": plt.cm.viridis(0.15), "rho2": plt.cm.viridis(0.55),
              "hole": plt.cm.viridis(0.85)}
    marks = {"rho1": "o", "rho2": "s", "hole": "^"}
    labels = {"rho1": r"$\rho_1$", "rho2": r"$\rho_2$", "hole": r"$1-\rho_1-\rho_2$"}
    with plt.rc_context(PRES_RC):
        fig, ax = plt.subplots(figsize=(5.0, 3.8))
        for N, filled in ((6, False), (8, True)):
            S = ex.solve(N, ex.article_rates(BETA0, BETA0))
            i = np.arange(1, N + 1)
            for k in ("rho1", "rho2", "hole"):
                ax.plot(i, S[k], "-", marker=marks[k], color=colors[k], lw=1.0, ms=4.5,
                        mfc=colors[k] if filled else "white")
        for k in ("rho1", "rho2", "hole"):
            ax.plot([], [], "-", marker=marks[k], color=colors[k], lw=1.0, ms=4.5,
                    label=labels[k])
        ax.plot([], [], "o", color="0.3", mfc="white", ms=4.5, label="$N=6$")
        ax.plot([], [], "o", color="0.3", ms=4.5, label="$N=8$")
        ax.legend(loc="upper center", ncol=5, columnspacing=1.0, handletextpad=0.4)
        ax.set(xlim=(0.5, 8.5), ylim=(0, 0.75), xlabel="site $i$", ylabel="density")
        save(fig, os.path.join(FIG_DIR, name))
    caption(name, "exact stationary density profiles of species 1 (circles), species 2 "
            "(squares) and holes (triangles) vs site i; open symbols N = 6, filled N = 8; "
            "alpha1 = alpha2 = delta = 1, beta1 = beta2 = 0.275; lines join the exact site "
            "values. CP symmetry: rho2(i) = rho1(N+1-i)")


def hdr_cells(p, mass):
    """Highest-probability set of lattice points holding at least the given mass.

    Points (n1, n2) are added in order of decreasing p until the cumulative probability
    reaches mass; returns (boolean mask over p, mass actually enclosed).
    """
    order = np.argsort(p, axis=None)[::-1]
    cum = np.cumsum(p.flat[order])
    k = int(np.searchsorted(cum, mass * cum[-1])) + 1      # number of points needed
    mask = np.zeros(p.size, bool)
    mask[order[:k]] = True
    return mask.reshape(p.shape), cum[k - 1] / cum[-1]


def cell_outline(ax, mask, **kw):
    """Outline of the union of unit cells centred on the True points of mask[n1, n2]."""
    up = 40                                                 # sub-pixels per cell
    img = np.kron(mask.T.astype(float), np.ones((up, up)))  # rows: n2, columns: n1
    n = mask.shape[0]
    x = (np.arange(n * up) + 0.5) / up - 0.5
    img = np.pad(img, 1)                                    # close outlines at the border
    x = np.concatenate([[x[0] - 1 / up], x, [x[-1] + 1 / up]])
    ax.contour(x, x, img, levels=[0.5], **kw)


def figure_TE2(N=6):
    S = ex.solve(N, ex.article_rates(BETA0, BETA0))
    p = S["p_joint"]                                         # p[n1, n2]
    sets = {q: hdr_cells(p, q) for q in (0.75, 0.25)}
    name = f"TE2_exact_p_n1n2_N{N}.{PRES_EXT}"
    n = np.arange(N + 1)
    n1, n2 = np.meshgrid(n, n, indexing="ij")
    edges = np.arange(N + 2) - 0.5
    with plt.rc_context(PRES_RC):
        fig, ax = plt.subplots(figsize=(4.6, 4.0))
        img = np.ma.masked_where(n1 + n2 > N, p)             # forbidden n1 + n2 > N: blank
        mesh = ax.pcolormesh(edges, edges, img.T, cmap="viridis", vmin=0)
        cb = fig.colorbar(mesh, ax=ax, pad=0.03, fraction=0.046)
        cb.set_label(r"$p(n_1, n_2)$")
        cb.ax.minorticks_off()
        for q, lw, ls in ((0.75, 1.2, "--"), (0.25, 1.8, "-")):    # black with a white halo
            halo = [matplotlib.patheffects.withStroke(linewidth=lw + 2.0, foreground="white")]
            cell_outline(ax, sets[q][0], colors=["k"], linewidths=lw, linestyles=ls,
                         path_effects=halo)
            ax.plot([], [], ls, color="k", lw=lw, path_effects=halo, label=f"{int(q * 100)} %")
        ax.legend(loc="upper right")
        ax.set(xlim=(-0.5, N + 0.5), ylim=(-0.5, N + 0.5), xticks=n, yticks=n,
               xlabel="$n_1$", ylabel="$n_2$", aspect="equal")
        ax.minorticks_off()
        save(fig, os.path.join(FIG_DIR, name))
    i_max = np.unravel_index(np.argmax(p), p.shape)
    m1, m2 = np.sum(p * n1), np.sum(p * n2)
    corr = (np.sum(p * n1 * n2) - m1 * m2) / np.sqrt((np.sum(p * n1 ** 2) - m1 ** 2)
                                                     * (np.sum(p * n2 ** 2) - m2 ** 2))
    caption(name, f"exact joint distribution p(n1, n2), N = {N}, alpha = delta = 1, "
            f"beta1 = beta2 = {BETA0}: each cell is one of the {int(np.sum(n1 + n2 <= N))} "
            "allowed points, coloured by p (viridis); the region n1 + n2 > N is forbidden and "
            "left blank. Black outlines (white halo) on top: discrete highest-probability "
            "regions, i.e. the "
            "smallest sets of points, taken in order of decreasing p, that reach 75 % (dashed) "
            "and 25 % (solid) of the total probability; they enclose "
            + " and ".join(f"{100 * sets[q][1]:.1f} %" for q in (0.75, 0.25))
            + " (the excess comes from the discreteness). They play the role of the 75 %/25 % "
            "contours of Yesil & Yalabik Fig. 1, which are compared at N = 200 (F11); contours "
            f"interpolated over {int(np.sum(n1 + n2 <= N))} integer points would be "
            f"meaningless. Maximum at (n1, n2) = ({i_max[0]}, {i_max[1]}) and its mirror, "
            f"p = {p.max():.4f}; corr(n1, n2) = {corr:.3f} (the constraint n1 + n2 <= N alone "
            "makes it negative; not evidence of symmetry breaking)")


def figure_TE5():
    g = data_F7()                                            # data/F7_flip_time.csv
    name = f"TE5_exact_flip_time_N4-12.{PRES_EXT}"
    with plt.rc_context(PRES_RC):
        fig, ax = plt.subplots(figsize=(5.0, 3.8))
        ax.semilogy(g["N"], g["tau_flip"], "o", color=plt.cm.viridis(0.15), ms=6)
        ax.set(xlim=(3.5, 12.5), xticks=np.arange(4, 13), xlabel="system size $N$",
               ylabel=r"flip time $\tau_{\mathrm{flip}}$ (1/hop rate)")
        ax.xaxis.set_minor_locator(matplotlib.ticker.NullLocator())
        ax.set_yticks([40, 60, 100, 200])
        ax.yaxis.set_major_formatter(matplotlib.ticker.FormatStrFormatter("%g"))
        ax.yaxis.set_minor_formatter(matplotlib.ticker.NullFormatter())
        save(fig, os.path.join(FIG_DIR, name))
    lnt = np.log(g["tau_flip"])
    slopes = np.diff(lnt) / np.diff(g["N"])
    caption(name, "exact flip time tau_flip = 1/(slowest CP-odd relaxation rate) of the "
            f"generator vs N, N = {int(g['N'][0])}..{int(g['N'][-1])}, alpha = delta = 1, "
            f"beta1 = beta2 = {F7_BETA} (the rates of Evans et al. PRL 1995 Fig. 3); log y. "
            "tau_flip = " + ", ".join(f"{t:.1f} (N = {int(n)})"
                                      for n, t in zip(g["N"], g["tau_flip"]))
            + f". The slowest non-zero mode is CP-odd at every N. Local slope d ln tau / dN "
            f"falls from {slopes[0]:.2f} (N = 4->5) to {slopes[-1]:.2f} (N = 11->12): growth "
            "slower than exponential at these sizes. Same values as their Monte Carlo Fig. 4 "
            "in the same time unit (F7). Data: data/F7_flip_time.csv")


def figure_TE4(N=6, tau=30.0):
    path = os.path.join(DATA_DIR, "E4_floquet_N6_db0.100.csv")
    if not os.path.exists(path):
        ex.write_floquet_csv(N, BETA0, 0.1, [10.0, 30.0, 60.0, 120.0], path)
    d = read_csv(path)
    m = np.isclose(d["tau"], tau)
    t = np.append(d["t"][m], tau)                           # close the period: P(tau) = P(0)
    n1, n2 = np.append(d["n1"][m], d["n1"][m][0]), np.append(d["n2"][m], d["n2"][m][0])
    name = f"TE4_floquet_n_t_N{N}_tau{tau:g}.{PRES_EXT}"
    with plt.rc_context(PRES_RC):
        fig, ax = plt.subplots(figsize=(5.0, 3.6))
        ax.plot(t / tau, n1, "-", color=plt.cm.viridis(0.15), lw=1.4, label=r"$\langle n_1\rangle$")
        ax.plot(t / tau, n2, "-", color=plt.cm.viridis(0.7), lw=1.4, label=r"$\langle n_2\rangle$")
        ax.axvline(0.5, color="0.6", lw=0.7, zorder=0)
        ax.legend(loc="lower center", bbox_to_anchor=(0.5, 1.0), ncol=2)
        ax.set(xlim=(0, 1), xlabel=r"phase $t/\tau$", ylabel="mean particle number")
        save(fig, os.path.join(FIG_DIR, name))
    caption(name, f"exact periodic state under the square-wave drive (Floquet, Part E): "
            f"<n1>(t) and <n2>(t) over one period, N = {N}, beta0 = {BETA0}, dbeta = 0.1, "
            f"tau = {tau:g}; first half (t/tau < 1/2, thin line at 1/2): beta1 = 0.175, "
            "beta2 = 0.375; <n1>(t + tau/2) = <n2>(t) by CP symmetry. Data: "
            "data/E4_floquet_N6_db0.100.csv")


FIGURES = {"F5": figure_F5, "F6": figure_F6, "F7": figure_F7, "F8": figure_F8,
           "TE1": figure_TE1, "TE2": figure_TE2, "TE4": figure_TE4, "TE5": figure_TE5,
           "TE6": figure_TE6}


def main(argv=None):
    global RECOMPUTE
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawTextHelpFormatter)
    ap.add_argument("--recompute", action="store_true", help="rebuild the scan CSVs")
    ap.add_argument("--only", nargs="+", choices=list(FIGURES), default=list(FIGURES))
    args = ap.parse_args(argv)
    RECOMPUTE = args.recompute
    for key in args.only:
        t0 = time.perf_counter()
        FIGURES[key]()
        print(f"{key}: {time.perf_counter() - t0:.1f} s", flush=True)
    path = os.path.join(DATA_DIR, "fig_summary_2species.txt")
    old = {}
    if os.path.exists(path):                                 # keep captions of figures not redrawn
        for line in open(path):
            if line.startswith("caption "):
                old[line.split(":", 1)[0]] = line.rstrip("\n")
    for line in SUMMARY:
        old[line.split(":", 1)[0]] = line
    with open(path, "w", newline="\n") as f:
        f.write("\n".join(old.values()) + "\n")
    print(f"wrote {path}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
