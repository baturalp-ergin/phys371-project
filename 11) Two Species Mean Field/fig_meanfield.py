"""fig_meanfield.py - stage 11: figures of MEANFIELD_FIGURES.md ([MFF]): TM1-TM7, VM1-VM3.

Step 2 of [MF] Part J: TM1-TM4, VM1 and the check overlays of the published figures ([EFGM-L]
Fig. 1, [EFGM] Figs. 4a and 5a, [AHR] Fig. 20). Reads the products written by meanfield.py
(data/TM1-TM4, VM1 CSVs, MS3, MS4) and the stage-8 TL2 product in place; computes nothing new
except the N = 32 profiles of the [EFGM] check. The functions between "BEGIN COPY" and "END COPY"
are verbatim copies of stage-8 code (test M45): never edit them here. Captions go to
data/fig_summary_meanfield.txt, one line per PNG, written from the data.

    python fig_meanfield.py            all step-2 figures
"""

import importlib.util
import os
import sys

import numpy as np

VERSION = "1.0"
HERE = os.path.dirname(os.path.abspath(__file__))
FIGS = os.path.join(HERE, "figures")
REF = os.path.join(HERE, "Ref Figures")
MAIN = os.path.join(HERE, "..", "..")                    # the project folder with the 1995-2001 PDFs


def load(name, path):
    spec = importlib.util.spec_from_file_location(name, path)
    mod = importlib.util.module_from_spec(spec)
    sys.modules[name] = mod
    spec.loader.exec_module(mod)
    return mod


MF = load("meanfield", os.path.join(HERE, "meanfield.py"))
CAPTIONS = {}


# =============================================================================
# Copied verbatim from stage 8 ([MF] Part 0; test M45)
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


# BEGIN COPY from "8) Two Species Large N/fig_largeN.py" v1.1, function mpl_color; do not edit here
def mpl_color(v):
    import matplotlib
    return matplotlib.colormaps["viridis"](v)
# END COPY


# =============================================================================
# Published crops (rendered once from the PDFs; never overwritten) and their frame registration
# =============================================================================

PDF_EFGM_L = "- Evans et. al., Spontaneous Symmetry Breaking in a One Dimensional Driven Diffusive System, Cemal Hoca Önerisi.pdf"
PDF_EFGM = ("- Evans, Foster, Godrèche & Mukamel,“Asymmetric exclusion model with two species spontaneous "
            "symmetry breaking (Uzun, Cemal Hoca Önerisi).pdf")
PDF_AHR = ("Arndt et. al., First-order phase transitions in one-dimensional steady states (Potential first order "
           "extension).pdf")
CROPS = {   # file: (pdf, page index, clip in points, data range of the frame (x0, x1, y0, y1))
    "EFGM-L_fig1.png": (PDF_EFGM_L, 1, (312.0, 436.0, 603.0, 634.0), (0.0, 2.0, 0.0, 2.0)),
    "EFGM_fig4a.png": (PDF_EFGM, 19, (85.0, 62.0, 360.0, 158.0), (0.0, 32.0, 0.0, 1.0)),
    "EFGM_fig5a.png": (PDF_EFGM, 19, (85.0, 330.0, 360.0, 430.0), (0.0, 32.0, 0.0, 1.0)),
    "AHR_fig20.png": (PDF_AHR, 29, (150.0, 118.0, 460.0, 345.0), (0.0, 2.0, 0.0, 2.0)),
}


def crop(name):
    """Grey-level crop as a float array in [0, 1]; rendered at 300 dpi from the PDF if missing."""
    import matplotlib.image as mpimg
    path = os.path.join(REF, name)
    if not os.path.exists(path):
        import pymupdf
        pdf, page, clip, _ = CROPS[name]
        os.makedirs(REF, exist_ok=True)
        doc = pymupdf.open(os.path.join(MAIN, pdf))
        doc[page].get_pixmap(dpi=300, clip=pymupdf.Rect(*clip), colorspace=pymupdf.csGRAY).save(path)
    img = mpimg.imread(path)
    return img if img.ndim == 2 else img[..., :3].mean(axis=2)


def frame(img, dark=0.5, rel=0.8):
    """Pixel box (left, right, top, bottom) of the plot frame: in each half of the crop, the outermost
    column (row) whose dark-pixel count is at least rel times the largest count in that half (the
    frame line is the outermost long line; a dense data line inside may be nearly as long)."""
    d = img < dark
    c, r = d.sum(axis=0), d.sum(axis=1)
    w, h = len(c), len(r)
    lo = lambda v: float(np.nonzero(v >= rel * v.max())[0][0])
    hi = lambda v: float(np.nonzero(v >= rel * v.max())[0][-1])
    return lo(c[:w // 2]), w // 2 + hi(c[w // 2:]), lo(r[:h // 2]), h // 2 + hi(r[h // 2:])


def to_px(name, box, x, y):
    """Data -> pixel coordinates of a crop; points outside the frame's data range become nan."""
    x0, x1, y0, y1 = CROPS[name][3]
    L, R, T, B = box
    x, y = np.asarray(x, float), np.asarray(y, float)
    out = (x < x0) | (x > x1) | (y < y0) | (y > y1)
    x, y = np.where(out, np.nan, x), np.where(out, np.nan, y)
    return L + (x - x0) / (x1 - x0) * (R - L), B - (y - y0) / (y1 - y0) * (B - T)


def check_axes(fig, ax, name):
    img = crop(name)
    box = frame(img)
    ax.imshow(img, cmap="gray", vmin=0, vmax=1, interpolation="lanczos")
    ax.set_axis_off()
    ax.set_autoscale_on(False)
    return box


# =============================================================================
# Data readers (products of meanfield.py)
# =============================================================================

def tm1():
    rows = MF.read_ms1()
    lines = {}
    for k, a, b, lo, hi in rows:
        lines.setdefault(k, []).append((a, b, lo, hi))
    return {k: sorted(v) for k, v in lines.items()}


def curve(tm, kind):
    v = np.array([(a, b) for a, b, _, _ in tm[kind] if np.isfinite(b)])
    return v[:, 0], v[:, 1]


def fl(x):
    try:
        return float(x)
    except ValueError:
        return np.nan


def caption(png, text):
    CAPTIONS[os.path.basename(png)] = text


def save(fig, name):
    os.makedirs(os.path.dirname(name), exist_ok=True)
    fig.savefig(name, bbox_inches="tight", pad_inches=0.03)
    return name


# One colour code for every TM figure (user decision 2026-12-16): symmetric state teal (dashed where unstable),
# raw broken state dark purple, CP-symmetrised vermillion, exact black, KMC light-green markers
C_MF, C_SYM, C_CP, C_KMC = mpl_color(0.15), mpl_color(0.55), "#D55E00", mpl_color(0.85)


# =============================================================================
# TM1 and the [EFGM-L] Fig. 1 / [AHR] Fig. 20 checks
# =============================================================================

def fig_tm1(plt):
    tm = tm1()
    fig, axs = plt.subplots(1, 2, figsize=(7.0, 3.3), layout="constrained")
    ax = axs[0]
    for kind, ls in (("mc_ld", "-"), ("pitchfork", "-"), ("hl", "-")):
        a, b = curve(tm, kind)
        ax.plot(a, b, ls, color="k" if kind != "hl" else C_MF, lw=1.0)
    ax.set(xlim=(0, 2), ylim=(0, 2), xlabel=r"$\alpha$", ylabel=r"$\beta$")
    r = ax.twinx()
    r.set(ylim=(0, 2))
    r.set_yticks([1.35, 0.52, 0.17], ["MC", "LD", "hd-ld"])
    r.tick_params(axis="y", length=0, labelsize=8)
    r.minorticks_off()
    letter_above(ax, "a")
    ax = axs[1]
    a, b1 = curve(tm, "pitchfork")
    a2, b2 = curve(tm, "hl")
    ax.fill_between(a2, b2, np.interp(a2, a, b1), color=C_MF, alpha=0.25, lw=0)
    ax.plot(a, b1, "-", color="k", lw=1.0)
    ax.plot(a2, b2, "-", color=C_MF, lw=1.0)
    ta = np.array([t[0] for t in MF.AHR_TABLE1])
    tb = np.array([t[1] for t in MF.AHR_TABLE1])
    ax.plot(ta, tb, "D", mfc="none", mec="0.45", ms=4.5, mew=0.9)
    ax.plot([1.0], [0.275], "o", color="k", ms=4.5)
    ax.set(xlim=(0.3, 2), ylim=(0.25, 0.35), xlabel=r"$\alpha$", ylabel=r"$\beta$")
    r = ax.twinx()
    r.set(ylim=(0.25, 0.35))
    r.set_yticks([0.3, 0.346], ["hd-ld", "LD"])
    r.tick_params(axis="y", length=0, labelsize=8)
    r.minorticks_off()
    letter_above(ax, "b")
    png = save(fig, os.path.join(FIGS, "TM1_mf_phase_diagram_EFGM-L_fig1.png"))
    plt.close(fig)
    hl1, pf1 = [b for a, b, _, _ in tm["hl"] if a == 1.0][0], [b for a, b, _, _ in tm["pitchfork"] if a == 1.0][0]
    dev = [(t[0], [b for a, b, _, _ in tm["hl"] if abs(a - t[0]) < 1e-12][0] - t[1]) for t in MF.AHR_TABLE1]
    caption(png, f"TM1. Mean-field phase diagram, symmetric rates (alpha1 = alpha2 = alpha, beta1 = beta2 = beta, "
            f"delta = 1, N -> infinity, closed form A.2; {len(tm['hl'])} alpha values 0.05-2). (a) MC/LD: "
            f"alpha beta/(alpha + beta) = 1/2, i.e. beta = alpha/(2 alpha - 1) (black, top right); LD/ld-ld pitchfork: "
            f"asymmetric ld-ld roots appear, equal to the analytic beta(1 - s)/alpha = 1 - 3s, s = alpha beta/(alpha + beta) "
            f"(black, lower); ld-ld/hd-ld: alpha1*(hd-ld) = beta (dark). Regions named on the right axis; the ld-ld "
            f"window lies between the two lower lines. (b) Zoom: ld-ld window shaded; open grey diamonds: [AHR] Table I "
            f"beta_crit(alpha) (exact/Monte Carlo; alpha = 0.25, 0.1865, lies below the zoom); filled black: the KMC working point (1, 0.275). At alpha = 1, "
            f"beta_HL = {hl1:.5f} and the pitchfork is at {pf1:.5f} = 1/3; mean field places the transition "
            f"{hl1 - 0.275:.3f} above [AHR]'s beta_crit = 0.275 (deviation beta_HL - beta_crit: "
            + ", ".join(f"{a:g}: {d:+.3f}" for a, d in dev) + ").")
    # [EFGM-L] Fig. 1 check
    fig, ax = plt.subplots(figsize=(5.0, 3.9), layout="constrained")
    name = "EFGM-L_fig1.png"
    box = check_axes(fig, ax, name)
    for kind in ("mc_ld", "pitchfork", "hl"):
        a, b = curve(tm, kind)
        ax.plot(*to_px(name, box, a, b), "-", color="tab:red", lw=0.8, alpha=0.8)
    png = save(fig, os.path.join(REF, "EFGM-L_fig1_check.png"))
    plt.close(fig)
    caption(png, f"Check: our TM1(a) boundaries (red) over the [EFGM-L] Fig. 1 crop (PRL p. 209), registered on the "
            f"frame (0-2 on both axes; frame box {tuple(int(v) for v in box)} px). Read by eye (M5).")
    # [AHR] Fig. 20 check (h = 0.1)
    fig, ax = plt.subplots(figsize=(4.6, 4.6), layout="constrained")
    name = "AHR_fig20.png"
    box = check_axes(fig, ax, name)
    pts = np.array([(a, b) for a, b, _, _ in tm["set_ahr_h0.1"]])
    ax.plot(*to_px(name, box, pts[:, 0], pts[:, 1]), ".", color="tab:red", ms=2.0)
    png = save(fig, os.path.join(REF, "AHR_fig20_check.png"))
    plt.close(fig)
    caption(png, f"Check: [AHR] Fig. 20 (mean field, h = 0.1; scanned p. 812) with our boundaries (red dots: beta "
            f"where the set of valid closed-form states of closed_form(alpha, alpha, beta(1 + h), beta(1 - h)) changes, "
            f"{len(pts)} points over {len(tm['mc_ld'])} alphas); frame 0-2 on both axes, box "
            f"{tuple(int(v) for v in box)} px. h_crit(beta = 0.1) = {MF.h_crit(0.1):.5f} ([AHR]: 0.2281) (M6).")


# =============================================================================
# [EFGM] Figs. 4a / 5a check (N = 32 mean-field profiles, M18)
# =============================================================================

def fig_efgm(plt):
    pr = MF.efgm_profiles()
    fig, axs = plt.subplots(2, 1, figsize=(6.0, 4.6), layout="constrained")
    i = np.arange(1, 33)
    for ax, (b, name) in zip(axs, ((0.333, "EFGM_fig4a.png"), (0.1, "EFGM_fig5a.png"))):
        box = check_axes(fig, ax, name)
        for key, col in (("p", "tab:red"), ("m", "tab:blue"), ("h", "tab:green")):
            ax.plot(*to_px(name, box, i, pr[b][key]), "-", color=col, lw=0.9, alpha=0.85)
    png = save(fig, os.path.join(REF, "EFGM_fig45a_check.png"))
    plt.close(fig)
    caption(png, "Check: [EFGM] Figs. 4a (beta = 0.333, ld-ld, top) and 5a (beta = 0.1, hd-ld, bottom), mean field "
            "N = 32, alpha = q = 1 (scanned p. 88), with our lattice mean-field p (red), m (blue), h (green) at sites "
            "1-32 (frame: site 0-32, density 0-1). Bulk (site 16): " + "; ".join(
                f"beta = {b}: p {pr[b]['p'][15]:.4f}, m {pr[b]['m'][15]:.4f}, h {pr[b]['h'][15]:.4f}" for b in pr)
            + " (M18).")


# =============================================================================
# TM2 - plateau densities
# =============================================================================

def fig_tm2(plt):
    d = MF.read_sections(os.path.join(MF.DATA, "TM2_plateaus.csv"))["main"]
    pl = MF.tl2_plateaus()
    with open(pl["path"]) as f:
        lines = [ln for ln in f if not ln.startswith("#")]
    t = np.genfromtxt(lines, delimiter=",", names=True)
    a1 = MF.pick_branch(MF.closed_form(1, 1, 0.2675, 0.2675), "hd-ld")["a1s"]
    fig, axs = plt.subplots(1, 2, figsize=(7.0, 3.0), layout="constrained")
    ax = axs[0]
    for k, n1 in enumerate((45, 50, 55, 60)):
        s = t[t["n1"] == n1]
        e = np.maximum(s["err_blocks"], s["err_seeds"])
        c = mpl_color(0.1 + 0.25 * k)
        ax.fill_between(s["i"], s["rho"] - e, s["rho"] + e, color=c, alpha=0.25, lw=0)
        ax.plot(s["i"], s["rho"], "-", color=c, lw=0.9, label=f"$n_1$ = {n1}")
    ax.axhline(a1, ls="--", color="k", lw=0.9)
    ax.axhline(1 - 0.2675, ls="--", color="k", lw=0.9)
    ax.axhline(0.2675, ls=":", color="0.5", lw=0.9)
    ax.set(xlim=(1, 100), ylim=(0, 1), xlabel="site $i$", ylabel=r"$\rho_{n_1}(i)$")
    letter_above(ax, "a")
    ax = axs[1]
    b = np.array([fl(r["beta"]) for r in d])
    ax.plot(b, [fl(r["alpha1_star"]) for r in d], "-", color=C_MF, label=r"MF $\alpha_1^*$")
    ax.plot(b, [fl(r["one_minus_beta"]) for r in d], "--", color=C_MF, label=r"MF $1-\beta$")
    ax.plot([0.2675], [pl["rho_minus"][0]], "o", color=C_KMC, mec="k", mew=0.5, ms=5, label=r"KMC $\rho_-$")
    ax.plot([0.2675], [pl["rho_plus"][0]], "s", color=C_KMC, mec="k", mew=0.5, ms=5, label=r"KMC $\rho_+$")
    ax.set(xlim=(0.15, 0.345), ylim=(0.0, 1.0), xlabel=r"$\beta$", ylabel="plateau density")
    top = ax.secondary_xaxis("top")
    top.set_xticks([0.275, 0.32896], [r"$\beta_{crit}$", r"$\beta_{HL}$"])
    top.minorticks_off()
    letter_above(ax, "b")
    fig.legend(*axs[0].get_legend_handles_labels(), loc="outside lower left", ncol=4)
    fig.legend(*axs[1].get_legend_handles_labels(), loc="outside lower right", ncol=2)
    png = save(fig, os.path.join(FIGS, "TM2_mf_vs_kmc_plateaus_N100_b0.2675.png"))
    plt.close(fig)
    (rm, em), (rp, ep) = pl["rho_minus"], pl["rho_plus"]
    caption(png, f"TM2. Plateau densities at N = 100, beta = 0.2675 (alpha = delta = 1). (a) KMC conditioned profiles "
            f"rho_n1(i) (stage-8 TL2, n1 > n2, n1 = 45, 50, 55, 60; bands +-1 sigma); dashed: mean-field plateaus alpha1* = "
            f"{a1:.5f} (lower) and 1 - beta = 0.7325 (upper); grey dotted: the one-species expectation rho_- = beta. "
            f"(b) Mean-field alpha1*(beta) and 1 - beta against beta (hd-ld branch, N -> infinity) with the KMC pair "
            f"([L2S] L13: sites 11-25 / 76-90, n1 = 45-60): rho_- = {rm:.4f} +- {em:.4f}, rho_+ = {rp:.4f} +- {ep:.4f} "
            f"(errors smaller than the markers). rho_- - alpha1* = {rm - a1:+.4f} against rho_- - beta = {rm - 0.2675:+.4f}: "
            f"the low plateau is the effective entry rate alpha1*, not beta; rho_+ - (1 - beta) = {rp - 0.7325:+.4f} (M24).")


# =============================================================================
# TM3 - static N = 200 against KMC
# =============================================================================

def fig_tm3(plt):
    d = MF.read_sections(os.path.join(MF.DATA, "TM3_static_vs_beta.csv"))
    sc, pt = d["scan"], d["points"]
    b = np.array([fl(r["beta"]) for r in sc])
    Js = np.array([fl(r["J_sym"]) for r in sc])
    st = np.array([r["sym_class"] == "stable" for r in sc])
    br = np.array([r["broken"] == "True" for r in sc])
    Jb = np.array([fl(r["J_b"]) for r in sc])
    dn = np.array([fl(r["dn_b"]) for r in sc])
    import re
    hdr = open(os.path.join(MF.DATA, "TM3_static_vs_beta.csv")).read()
    m = re.search(r"restarted from the closed-form ld-ld root at beta = \[([\d.]+)\]", hdr)
    b_re = float(m.group(1)) if m else np.inf
    seg = [br & (b < b_re), br & (b >= b_re)]          # hd-ld and ld-ld parts: not joined across the gap

    def kmc(kind, b1, b2, q):
        r = [x for x in pt if x["kind"] == kind and fl(x["b1"]) == b1 and fl(x["b2"]) == b2 and x["quantity"] == q][0]
        return fl(r["mf"]), fl(r["mf_cp"]), fl(r["kmc"]), max(fl(r["kmc_err_blocks"]), fl(r["kmc_err_seeds"]))

    fig, axs = plt.subplots(1, 3, figsize=(7.2, 2.6), layout="constrained")
    for ax, which in ((axs[0], "J"), (axs[1], "dn")):
        if which == "J":
            ax.plot(b[~st], Js[~st], "--", color=C_SYM, lw=1.0, label="MF symmetric (unstable)")
            ax.plot(b[st], Js[st], "-", color=C_SYM, lw=1.0, label="MF symmetric (stable)")
            for k, sg in enumerate(seg):
                ax.plot(b[sg], Jb[sg], "-", color=C_MF, lw=1.2, label="MF broken" if k == 0 else None)
        else:
            ax.plot(b[~st], 0 * b[~st], "--", color=C_SYM, lw=1.0)
            ax.plot(b[st], 0 * b[st], "-", color=C_SYM, lw=1.0)
            for sg in seg:
                ax.plot(b[sg], dn[sg], "-", color=C_MF, lw=1.2)
        kb = np.array([0.265, 0.275, 0.285])
        if which == "J":
            v = np.array([kmc("R1", x, x, "J_sum")[2:] for x in kb]) / 2
        else:
            v = np.array([kmc("R1", x, x, "abs_dn")[2:] for x in kb]) / 200
        ax.fill_between(kb, v[:, 0] - v[:, 1], v[:, 0] + v[:, 1], color=C_KMC, alpha=0.3, lw=0)
        ax.plot(kb, v[:, 0], "o", color=C_KMC, mec="k", mew=0.5, ms=4, label="KMC R1")
        top = ax.secondary_xaxis("top")
        top.set_xticks([0.275, 0.32896], [r"$\beta_{crit}$", r"$\beta_{HL}$"])
        top.minorticks_off()
        ax.set(xlim=(0.15, 0.40), xlabel=r"$\beta$")
    axs[0].set(ylabel=r"$(J_1+J_2)/2$", ylim=(0.09, 0.21))
    axs[1].set(ylabel=r"$\langle|n_1-n_2|\rangle/N$", ylim=(-0.02, 0.8))
    letter_above(axs[0], "a")
    letter_above(axs[1], "b")
    ax = axs[2]
    qs = ("J1", "J2", "n1", "n2")
    for j, ((b1, b2), fill, dx) in enumerate((((0.175, 0.375), True, -0.15), ((0.225, 0.325), False, 0.15))):
        for i, q in enumerate(qs):
            mf, _, k, e = kmc("DR7", b1, b2, q)
            x0 = i + dx
            ax.fill_between([x0 - 0.12, x0 + 0.12], -e / k, e / k, color=C_KMC, alpha=0.45, lw=0,
                            label=r"KMC $\pm1\sigma$" if (i, j) == (0, 0) else None)
            ax.plot([x0], [(mf - k) / k], "o", mfc=C_MF if fill else "white", mec=C_MF, ms=4.5, mew=0.9,
                    label=f"MF, ({b1}, {b2})" if i == 0 else None)
    ax.axhline(0.0, color="k", lw=0.6)
    ax.set_xticks(range(4), ["$J_1$", "$J_2$", "$n_1$", "$n_2$"])
    ax.minorticks_off()
    ax.set(xlim=(-0.5, 3.5), ylim=(-0.006, 0.018), ylabel="(MF $-$ KMC)/KMC")
    ax.yaxis.set_major_formatter(plt.FuncFormatter(lambda v, _: f"{100 * v:.1f}%"))
    letter_above(ax, "c")
    fig.legend(*axs[0].get_legend_handles_labels(), loc="outside lower left", ncol=2)
    fig.legend(*axs[2].get_legend_handles_labels(), loc="outside lower right", ncol=1)
    png = save(fig, os.path.join(FIGS, "TM3_mf_vs_kmc_static_N200.png"))
    plt.close(fig)
    vals = {(b1, b2): {q: kmc("DR7", b1, b2, q) for q in qs} for b1, b2 in ((0.175, 0.375), (0.225, 0.325))}
    lastb = b[br].max()
    caption(png, "TM3. Static N = 200, alpha = delta = 1. (a) Mean current (J1 + J2)/2 and (b) <|n1 - n2|>/N against "
            f"beta = beta1 = beta2 (0.15-0.40): lattice mean field, broken species-1-dominant branch (dark; stable at every "
            f"point; hd-ld below {b_re} and ld-ld from {b_re}, restarted there from the closed-form ld-ld root because "
            f"natural continuation fails where the species-1 shock crosses the lattice, so the two parts are not "
            f"joined; last broken point {lastb:.5f}) and symmetric "
            "branch (dashed where unstable, solid where stable, beta > 1/3); KMC R1 (5 seeds each, band +-1 sigma). MF "
            "J and |n1-n2| are CP-invariant, so raw = symmetrised. KMC vs MF: " + "; ".join(
                f"beta = {x}: (J1+J2)/2 {kmc('R1', x, x, 'J_sum')[2] / 2:.5f} vs {kmc('R1', x, x, 'J_sum')[0] / 2:.5f}, "
                f"|n1-n2|/N {kmc('R1', x, x, 'abs_dn')[2] / 200:.4f} vs {kmc('R1', x, x, 'abs_dn')[0] / 200:.4f}"
                for x in (0.265, 0.275, 0.285)) + ". The mean-field broken phase extends to 1/3 (hd-ld to 0.329), "
            "the KMC one ends near 0.275. (c) Explicitly asymmetric static points (stage-9 DR7, 5 seeds): relative deviation (MF - KMC)/KMC of J1, J2, "
            "n1, n2 for the species-1-dominant mean-field state (raw, not symmetrised: the rates break CP); filled "
            "(0.175, 0.375), open (0.225, 0.325); light bands: KMC +-1 sigma relative error. " + "; ".join(
                f"({b1}, {b2}): " + ", ".join(f"{q} {100 * (v[0] - v[2]) / v[2]:+.2f}% (KMC +-{100 * v[3] / v[2]:.2f}%)"
                                              for q, v in vals[(b1, b2)].items()) for b1, b2 in vals)
            + " (M22, M23).")


# =============================================================================
# TM4 - small N against the exact solution; instability loci
# =============================================================================

def fig_tm4(plt):
    d = MF.read_sections(os.path.join(MF.DATA, "TM4_small_N.csv"))
    sm, lo = d["small_N"], d["locus"]
    N = np.array([int(r["N"]) for r in sm])
    g = lambda k: np.array([fl(r[k]) for r in sm])
    fig = plt.figure(figsize=(7.0, 3.2), layout="constrained")
    gs = fig.add_gridspec(2, 2, width_ratios=(1, 1.15))
    aJ, an, al = fig.add_subplot(gs[0, 0]), fig.add_subplot(gs[1, 0]), fig.add_subplot(gs[:, 1])
    for ax, q, lab in ((aJ, "J", "$J$"), (an, "n", r"$\langle n\rangle/N$")):
        scale = N if q == "n" else 1
        ax.plot(N, g(q + "_ex") / scale, "-", color="k", lw=0.8)
        ax.plot(N, g(q + "_ex") / scale, "o", color="k", ms=3.5, label="exact")
        ax.plot(N, g(q + "_cp") / scale, "-", color=C_CP, lw=1.2, label="MF CP-symmetrised")
        stb = np.array([r["sym_class"] == "stable" for r in sm])
        last = N[stb].max()                                 # symmetric state stable up to N = last
        ys = g(q + "_sym") / scale
        ax.plot(N[N <= last], ys[N <= last], "-", color=C_SYM, lw=1.0, label="MF symmetric (stable)")
        ax.plot(N[N >= last], ys[N >= last], "--", color=C_SYM, lw=1.0, label="MF symmetric (unstable)")
        ax.set(xlim=(2, 10), ylabel=lab)
    aJ.tick_params(labelbottom=False)
    an.set(xlabel="$N$")
    letter_above(aJ, "a")
    pick = lambda src: np.array([(int(r["N"]), fl(r["beta"])) for r in lo if r["source"] == src and r["beta"] != "none"])
    s, o = pick("mf_sym"), pick("mf_osc")
    te = [(r["N"], fl(r["beta"])) for r in lo if r["source"] == "exact_TE6"]
    al.plot(s[:, 0], s[:, 1], "-o", color=C_MF, ms=2.5, lw=1.2, label=r"MF $\beta_{sym}(N)$")
    al.plot(o[:, 0], o[:, 1], "--s", color=C_SYM, ms=2.5, lw=1.0, label=r"MF $\beta_{osc}(N)$")
    tx = np.array([int(p.split("-")[0]) + 0.5 for p, _ in te])
    al.plot(tx, [v for _, v in te], "o", mfc="none", mec="k", ms=4.5, mew=0.9, label="exact (TE6)")
    al.axhline(0.275, color="k", lw=0.7)
    al.axhline(1 / 3, color="0.5", lw=0.7, ls="--")
    al.set(xscale="log", xlim=(2.5, 500), ylim=(0.15, 0.35), xlabel="$N$", ylabel=r"$\beta$")
    r = al.twinx()
    r.set(ylim=(0.15, 0.35))
    r.set_yticks([0.275, 1 / 3], [r"$\beta_{crit}$", "1/3"])
    r.minorticks_off()
    letter_above(al, "b")
    h1, l1 = aJ.get_legend_handles_labels()
    h2, l2 = al.get_legend_handles_labels()
    fig.legend(h1 + h2, l1 + l2, loc="outside lower center", ncol=3)
    png = save(fig, os.path.join(FIGS, "TM4_mf_vs_exact_small_N.png"))
    plt.close(fig)
    q6 = [r for r in sm if r["N"] == "6"][0]
    caption(png, "TM4. Small N, alpha = delta = 1. (a) J and <n>/N per species at beta = 0.275, N = 2-10: exact (black, "
            "folder-5 solver), mean-field CP-symmetrised (average of the broken state and its mirror; equal to the "
            "symmetric state for N <= 4, where it is the only state) and the mean-field symmetric state (teal, solid where "
            "stable, dashed where unstable). "
            f"N = 6: exact J = {fl(q6['J_ex']):.5f}, n = {fl(q6['n_ex']):.4f}; MF symmetrised {fl(q6['J_cp']):.5f}, "
            f"{fl(q6['n_cp']):.4f}; MF symmetric {fl(q6['J_sym']):.5f}, {fl(q6['n_sym']):.4f}. (b) Instability loci "
            "against N (log axis): beta_sym(N) = zero of the leading real CP-odd eigenvalue of the symmetric state "
            "(pitchfork, solid, dark: the broken state is born there), beta_osc(N) = zero of the leading complex pair "
            "(CP-even oscillatory mode of the symmetric state, dashed teal; none "
            "for N <= 20), exact Binder crossings of TE6 (delta = 1, open circles at N + 1/2 of each pair N-(N+1)); thin "
            "lines at beta_crit = 0.275 and 1/3. Mean field breaks the symmetry from N = 5 at beta = 0.275 "
            f"(beta_sym(5) = {s[s[:, 0] == 5][0, 1]:.4f}) and its locus reaches 1/3 by N = 20 "
            f"(|beta_sym(20) - 1/3| = {abs(s[s[:, 0] == 20][0, 1] - 1 / 3):.0e}), while the exact loci "
            + ", ".join(f"{v:.3f}" for _, v in te) + " climb slowly towards 0.275 (M16, M19, M21).")


# =============================================================================
# VM1 - static numerics
# =============================================================================

def fig_vm1(plt):
    d = MF.read_sections(os.path.join(MF.DATA, "VM1_static_convergence.csv"))
    floor = 1e-17
    fig, axs = plt.subplots(1, 3, figsize=(7.2, 2.5), layout="constrained")
    ax = axs[0]
    for (b, br), m, c in (((0.275, "hd-ld"), "o", mpl_color(0.1)), ((0.4, "sym"), "s", mpl_color(0.5)),
                          ((2.0, "sym"), "^", mpl_color(0.8))):
        q = [r for r in d["conv"] if fl(r["beta"]) == b and r["branch"] == br]
        N = np.array([int(r["N"]) for r in q])
        v = np.array([max(fl(r["dJ1"]), fl(r["dJ2"])) for r in q])
        ax.plot(N, np.maximum(v, floor), "-", color=c, lw=0.9)
        ax.plot(N[v > 0], v[v > 0], m, color=c, ms=3.5, label={0.275: "hd-ld 0.275", 0.4: "LD 0.40", 2.0: "MC 2"}[b])
        ax.plot(N[v == 0], np.full((v == 0).sum(), floor), m, mfc="none", mec=c, ms=3.5)
    ax.set(xscale="log", yscale="log", xlabel="$N$", ylabel=r"$|J_{lat}-J_{closed}|$", ylim=(3e-18, 1e-1))
    letter_above(ax, "a")
    ax = axs[1]
    for (b, br), m, c in (((0.275, "hd-ld"), "o", mpl_color(0.1)), ((0.4, "sym"), "s", mpl_color(0.5)),
                          ((2.0, "sym"), "^", mpl_color(0.8))):
        q = [r for r in d["bvp"] if fl(r["beta"]) == b]
        N = np.array([int(r["N"]) for r in q])
        ax.plot(N, [fl(r["prof_max"]) for r in q], "-" + m, color=c, ms=3.5, lw=0.9)
        dJ = np.array([fl(r["dJ_max"]) for r in q])
        ax.plot(N, np.maximum(dJ, floor), ":", color=c, lw=0.9)
        ax.plot(N[dJ > 0], dJ[dJ > 0], m, mfc="none", mec=c, ms=3.5)
        ax.plot(N[dJ == 0], np.full((dJ == 0).sum(), floor), m, mfc="none", mec=c, ms=3.5)
    from matplotlib.lines import Line2D
    keyb = [Line2D([], [], ls="-", marker="o", color="0.35", ms=3.5, lw=0.9, label="profile difference"),
            Line2D([], [], ls=":", marker="o", mfc="none", color="0.35", ms=3.5, lw=0.9, label=r"$|\Delta J|$")]
    ax.set(xscale="log", yscale="log", xlabel="$N$", ylabel="BVP $-$ lattice", ylim=(3e-18, 1e-1))
    ax.set_xticks([100, 200, 400, 800], ["100", "200", "400", "800"])
    ax.xaxis.set_minor_formatter(plt.NullFormatter())
    letter_above(ax, "b")
    ax = axs[2]
    q = d["beta1"]
    N = np.array([int(r["N"]) for r in q])
    x = 1 / N
    ax.plot(x, [fl(r["J_mf"]) for r in q], "-", color=C_MF, lw=1.2, label="MF lattice")
    ax.plot(x, [fl(r["J_exact"]) for r in q], "-", color="k", lw=0.8, label="exact")
    k = np.array([fl(r["J_kmc"]) for r in q])
    e = np.array([fl(r["J_kmc_err"]) for r in q])
    ax.fill_between(x, k - e, k + e, color=C_KMC, alpha=0.3, lw=0)
    ax.plot(x, k, "o", color=C_KMC, mec="k", mew=0.5, ms=4, label="KMC R6")
    ax.axhline(0.25, color="0.6", lw=0.6, ls="--")
    ax.set(xlim=(0, 0.021), xlabel="$1/N$", ylabel=r"$J$ ($\beta = 1$)")
    letter_above(ax, "c")
    h1, l1 = axs[0].get_legend_handles_labels()
    h3, l3 = axs[2].get_legend_handles_labels()
    fig.legend(h1 + keyb + h3, l1 + [k.get_label() for k in keyb] + l3, loc="outside lower center", ncol=4)
    png = save(fig, os.path.join(FIGS, "VM1_mf_static_convergence.png"))
    plt.close(fig)
    mc = [r for r in d["conv"] if r["beta"] == "2.0"]
    b1 = q
    caption(png, "VM1. Static numerics, alpha = delta = 1. (a) |J_lattice(N) - J_closed form| (larger species) for hd-ld "
            "(beta = 0.275), LD (0.40) and MC (beta = 2), N = 10-800; open markers on the bottom line are exact zeros "
            "(drawn at 1e-17): the LD and HD currents are fixed by the flat plateau, so the lattice error is "
            "exponentially small (below round-off from N = 50); MC: " + ", ".join(
                f"{fl(r['dJ1']):.1e}" for r in mc) + f" (N = 10-800, slope -2). (b) Continuum BVP (B.6; reservoir sites 0 and "
            "N+1 at x = 0 and N+1) minus lattice: max profile difference over sites 6 ... N-5 (solid line, filled markers) "
            "and |dJ| (dotted line, open markers); open markers on the bottom line at 1e-17 mean exactly zero. For hd-ld "
            "and LD the profile difference does not fall with N: the continuum and lattice boundary layers differ at a "
            "fixed width in sites, while the bulk agrees (M17). (c) beta = 1 line: lattice MF J(N), exact (N+1)/(2(2N+1)) and KMC "
            "R6 (stage 8 VL1, (J1+J2)/2, band +-1 sigma) against 1/N; MF - 1/4 = " + ", ".join(
                f"{fl(r['J_mf']) - 0.25:.1e}" for r in b1) + " (N = 50-400, slope -2), exact - 1/4 = " + ", ".join(
                f"{fl(r['J_exact']) - 0.25:.1e}" for r in b1) + " (slope -1) (M12, M17).")


# =============================================================================
# TM5, TM6, VM2 (step 3, driven mean field)
# =============================================================================

def last_area(fam, tau, ic="L"):
    """One-lobe A/N^2 of the last period integrated (for open markers of not-converged points)."""
    d = MF.read_md(MF.md_path(fam, 200, {"MD1": 0.1, "MD2": 0.05}[fam], MF.B0, tau, ic))
    A, _, _ = MF.one_lobe(d["phase"]["n1_sym"], d["phase"]["n2_sym"])
    return A / 200 ** 2


TOPMARK = {"mf": ("v", C_CP, r"MF $\tau_c$"), "lin": ("v", "0.15", "KMC onset (ii), linear fit (D29)"),
           "thr": ("v", "0.6", "KMC onset (i), threshold (D29)")}


def top_marks(ax, xs):
    """Small coloured triangles on the top spine (outside the data, clip off) at the named positions."""
    for key, x in xs.items():
        m, c, lab = TOPMARK[key]
        ax.plot([x], [1.0], m, color=c, ms=5, mec="k", mew=0.4, transform=ax.get_xaxis_transform(), clip_on=False,
                zorder=5, label=lab)


def log_tau_axis(ax):
    ax.set(xscale="log", xlim=(0.1, 60), xlabel=r"$\tau/N$")
    ax.set_xticks([0.1, 1, 10], ["0.1", "1", "10"])


def fig_tm5(plt):
    d = MF.read_driven_products()
    mf, br, kmc, ons, co = d["mf"], d["bracket"], d["kmc"], d["onsets"], d["coexistence"]
    fit = MF.q_zero_fit(MF.md_rows("MD2"))
    fig, axs = plt.subplots(1, 3, figsize=(7.2, 2.75), layout="constrained")
    cap = {}
    for ax, db, fam in ((axs[0], "0.1", "MD1"), (axs[1], "0.05", "MD2")):
        k = [r for r in kmc if r["dbeta"] == db]
        x, a, e = (np.array([fl(r[c]) for r in k]) for c in ("tau_over_N", "A_over_N2", "A_over_N2_err"))
        ax.fill_between(x, a - e, a + e, color=C_KMC, alpha=0.35, lw=0)
        ax.plot(x, a, "o", color=C_KMC, mec="k", mew=0.4, ms=2.8, label="KMC (TD8)")
        q = sorted((r for r in mf if r["family"] == fam and r["ic"] == "L"), key=lambda r: fl(r["tau"]))
        conv = [r for r in q if r["status"] == "period-tau" and np.isfinite(fl(r["A_over_N2"]))]
        ax.plot([fl(r["tau_over_N"]) for r in conv], [fl(r["A_over_N2"]) for r in conv], "-", color=C_CP, lw=1.2,
                label="MF CP-symmetrised (IC L)")
        nc = [r for r in q if r["status"] != "period-tau"]
        if nc:
            ax.plot([fl(r["tau_over_N"]) for r in nc], [last_area(fam, fl(r["tau"])) for r in nc], "x", color=C_CP,
                    ms=3.5, mew=0.8, label="MF not converged (last period)")
        b = [r for r in br if r["family"] == fam and r["ic"] == "L" and r["rule"] == "main_converged"][0]
        m3 = MF.read_md3(200, 0.1, "L") if db == "0.1" else None
        tc = (0.5 * (m3["lo"] + m3["hi"]) if m3 else 0.5 * (fl(b["lo"]) + fl(b["hi"]))) if db == "0.1" else fit["tau_c"]
        o = [r for r in ons if r["dbeta"] == db][0]
        ax.set(ylim=(0, 0.08), ylabel=r"one-lobe $|A|/N^2$")
        log_tau_axis(ax)
        top_marks(ax, {"mf": tc, "lin": fl(o["kmc_linear"]), "thr": fl(o["kmc_threshold"])})
        cap[db] = (b, tc, o, nc, conv)
    letter_above(axs[0], "a")
    letter_above(axs[1], "b")
    ax = axs[2]
    for r in co:
        if r["coexist"] == "True":
            t = fl(r["tau"]) / 200
            ax.axvspan(t / 1.06, t * 1.06, color="0.8", lw=0, zorder=0)
    for fam, db, m in (("MD1", 0.1, "o"), ("MD2", 0.05, "s")):
        for ic in ("L", "S"):
            q = sorted((r for r in mf if r["family"] == fam and r["ic"] == ic), key=lambda r: fl(r["tau"]))
            conv = [r for r in q if r["status"] == "period-tau"]
            tq = [fl(r["tau_over_N"]) for r in conv]
            Q = [fl(r["Q_over_N"]) for r in conv]
            if ic == "L":
                ax.plot(tq, Q, "-" + m, color=C_MF, ms=2.2, lw=1.0, label=rf"MF IC L, $\Delta\beta$ = {db}")
            else:
                ax.plot(tq, Q, m, mfc="none", mec=C_MF, ms=4.2, mew=0.6, label=rf"MF IC S, $\Delta\beta$ = {db}")
            nc = [r for r in q if r["status"] != "period-tau"]
            if nc:
                ax.plot([fl(r["tau_over_N"]) for r in nc],
                        [MF.read_md(MF.md_path(fam, 200, db, MF.B0, fl(r["tau"]), ic))["summary"]["last_period_Q_over_N"]
                         for r in nc], "x", color=C_MF, ms=3.5, mew=0.8)
    ax.set(ylim=(-0.02, 0.62), ylabel=r"$Q/N$")
    log_tau_axis(ax)
    letter_above(ax, "c")
    hs, ls_ = [], []
    for a in axs[:2]:
        for h, l in zip(*a.get_legend_handles_labels()):
            if l not in ls_:
                hs.append(h)
                ls_.append(l)
    h3, l3 = axs[2].get_legend_handles_labels()
    fig.legend(hs + h3, ls_ + l3, loc="outside lower center", ncol=4)
    png = save(fig, os.path.join(FIGS, "TM5_mf_vs_kmc_area_Q_vs_tau_N200.png"))
    plt.close(fig)
    ncoex = sum(1 for r in co if r["coexist"] == "True")
    txt = []
    for db in ("0.1", "0.05"):
        b, tc, o, nc, conv = cap[db]
        m3b = MF.read_md3(200, 0.1, "L") or {"lo": np.nan, "hi": np.nan}
        sat = [r for r in conv if abs(fl(r["tau_over_N"]) - 50) < 1e-9]
        if db == "0.1":
            mft = (f"MF tau_c/N in [{fl(b['lo']):g}, {fl(b['hi']):g}] (abrupt; largest locked / first following tau, "
                   f"IC L, converged orbits on the grid; MD3 bisection [{m3b['lo']:.4f}, {m3b['hi']:.4f}], marked at {tc:.3f})"
                   + (f", not converged in between: {b['points_between']}" if b["points_between"] else ""))
        else:
            mft = (f"MF tau_c/N = {fit['tau_c']:.2f} +- {fit['tau_c_err']:.2f} (continuous; fit Q/N = c (tau_c - "
                   f"tau)^g, g = {fit['g']:.3f} +- {fit['g_err']:.3f}; marked there)")
        txt.append(f"dbeta = {db}: {mft}" + (f"; MF A/N^2 at tau/N = 50: {fl(sat[0]['A_over_N2']):.5f}" if sat else ""))
        txt.append(f"KMC D29 onsets (one lobe): (i) threshold A/N^2 > 0.01 at {fl(o['kmc_threshold']):g}, (ii) linear fit "
                   f"{fl(o['kmc_linear']):g} +- {fl(o['kmc_linear_err']):g}; the same rules on MF: (i) "
                   f"{fl(o['mf_threshold']):g}, (ii) {fl(o['mf_linear']):.2f}; drift scale 2/V = {fl(o['two_over_V']):.2f}"
                   + (f"; not converged (crosses): " + ", ".join(f"{fl(r['tau_over_N']):g}" for r in nc) if nc else ""))
    caption(png, "TM5. Driven N = 200, beta0 = 0.275, alpha = delta = 1, log tau/N axes. (a) dbeta = 0.1, (b) dbeta = "
            "0.05: one-lobe hysteresis area |A|/N^2 (split at the diagonal crossings) against tau/N: KMC TD8 (stage 9, "
            "markers, band +-1 sigma) and the CP-symmetrised mean-field loop (IC L, converged period-tau orbits, line); "
            "crosses: not-converged points, area of the last period integrated. Triangles on the top spine: MF tau_c "
            "(vermillion), KMC D29 onset by the linear-fit rule (ii) (black) and by the threshold rule (i) (grey). "
            "(c) Mean-field dynamic order parameter Q/N = (1/tau) int (n1 - n2) dt / N (raw orbit), dbeta = 0.1 "
            "(circles) and 0.05 (squares); IC L filled with line, IC S open; crosses: last period of not-converged "
            f"points; grey bands: coexistence of different L and S orbits ({ncoex} taus). " + "; ".join(txt)
            + " (M32, M37, M39).")


def fig_tm6(plt):
    rows = MF.read_sections(os.path.join(MF.DATA, "TM6_loops.csv"))["main"]
    fig, axs = plt.subplots(2, 2, figsize=(4.6, 4.9), layout="constrained")
    info = []
    for ax, tau, (left, bottom), let in zip(axs.flat, (1000, 2000, 3000, 5000),
                                             ((True, False), (False, False), (True, True), (False, True)), "abcd"):
        q = [r for r in rows if fl(r["tau"]) == tau]
        g = lambda c: np.array([fl(r[c]) for r in q])
        ax.plot([0, 180], [0, 180], "-", color="0.7", lw=0.6)
        x, y = g("mf_n1_sym"), g("mf_n2_sym")
        ax.plot(np.r_[x, x[:1]], np.r_[y, y[:1]], "-", color=C_CP, lw=1.2, label="MF CP-symmetrised")
        k1, k2 = g("kmc_n1"), g("kmc_n2")
        ax.plot(k1[10::10], k2[10::10], "o", color=C_KMC, mec="k", mew=0.4, ms=3.5, label="KMC (TD7)")
        ax.plot(k1[:1], k2[:1], "o", mfc="none", mec="k", mew=0.8, ms=6, label="KMC, t = 0")
        ax.plot(x[:1], y[:1], "o", mfc="none", mec=C_CP, mew=0.8, ms=6, label="MF, t = 0")
        square_axes(ax, 180, left, bottom)
        ax.set_xticks([0, 60, 120, 180])
        ax.set_yticks([0, 60, 120, 180])
        top = ax.secondary_xaxis("top")
        top.set_xticks([90], [rf"$\tau$ = {tau}"])
        top.minorticks_off()
        top.tick_params(length=0)
        letter_above(ax, let)
        dist = np.sqrt(np.mean((x - k1) ** 2 + (y - k2) ** 2))
        info.append(f"tau = {tau}: MF {q[0]['mf_status']} {q[0]['mf_class']}, rms distance {dist:.1f} particles, "
                    f"max KMC error {max(g('kmc_n1_err').max(), g('kmc_n2_err').max()):.1f}")
    h, l = axs[0, 0].get_legend_handles_labels()
    fig.legend(h, l, loc="outside lower center", ncol=2)
    png = save(fig, os.path.join(FIGS, "TM6_mf_vs_kmc_loops_N200.png"))
    plt.close(fig)
    caption(png, "TM6. Loops <n1>(t_i), <n2>(t_i), N = 200, beta0 = 0.275, dbeta = 0.1, tau = 1000, 2000, 3000, 5000: "
            "KMC TD7 (stage 9, mean of the seeds, markers every 10th phase point, t = 0 large open black) and the "
            "CP-symmetrised mean-field orbit (IC L, line; t = 0 large open vermillion); grey: the diagonal. Both travel counter-clockwise from t = 0 "
            "(species 1 exits more slowly first, so n1 grows). " + "; ".join(info) + " (M38).")


def fig_vm2(plt):
    d = MF.read_sections(os.path.join(MF.DATA, "VM2_driven_validation.csv"))
    fig, axs = plt.subplots(1, 3, figsize=(7.2, 2.5), layout="constrained")
    ax = axs[0]
    rk = d["rk4"]
    dt = np.array([fl(r["dt"]) for r in rk])
    e1 = np.array([fl(r["err_n1"]) for r in rk])
    e2 = np.array([fl(r["err_n2"]) for r in rk])
    sl, b = np.polyfit(np.log(dt), np.log(e1), 1)
    ax.plot(dt, e1, "o", color=mpl_color(0.15), ms=3.5, label=r"$n_1$")
    ax.plot(dt, e2, "s", color=mpl_color(0.55), ms=3.5, label=r"$n_2$")
    ax.plot(dt, np.exp(b) * dt ** sl, "-", color="0.4", lw=0.8, label=f"fit, order {sl:.2f}")
    ax.set(xscale="log", yscale="log", xlabel=r"$\Delta t$", ylabel="max error (particles)")
    ax.set_xticks([0.025, 0.05, 0.1, 0.2], ["0.025", "0.05", "0.1", "0.2"])
    ax.xaxis.set_minor_formatter(plt.NullFormatter())
    letter_above(ax, "a")
    ax = axs[1]
    for tau, ls in ((30, "-"), (120, ":")):
        q = [r for r in d["n6"] if fl(r["tau"]) == tau]
        t = np.array([fl(r["t"]) for r in q]) / tau
        ax.plot(t, [fl(r["exact_n1"]) for r in q], ls, color="k", lw=0.9, label=rf"exact, $\tau$ = {tau}")
        ax.plot(t, [fl(r["mf_n1_sym"]) for r in q], ls, color=C_CP, lw=1.2, label=rf"MF sym., $\tau$ = {tau}")
    ax.set(xlim=(0, 1), ylim=(0, 6), xlabel=r"$t/\tau$", ylabel=r"$\langle n_1\rangle$ ($N$ = 6)")
    letter_above(ax, "b")
    ax = axs[2]
    for tau, c in ((1, mpl_color(0.1)), (10, mpl_color(0.5)), (100, mpl_color(0.8))):
        q = [r for r in d["n1"] if fl(r["tau"]) == tau]
        t = np.array([fl(r["t"]) for r in q]) / tau
        v = np.array([max(abs(fl(r["diff_n1_dt0.001"])), abs(fl(r["diff_n2_dt0.001"]))) for r in q])
        w = np.array([max(abs(fl(r["diff_n1_dt0.1"])), abs(fl(r["diff_n2_dt0.1"]))) for r in q])
        ax.plot(t, np.maximum(v, 1e-17), "-", color=c, lw=0.9, label=rf"$\tau$ = {tau}")
        ax.plot(t, np.maximum(w, 1e-17), ":", color=c, lw=0.9)
    ax.set(xlim=(0, 1), yscale="log", ylim=(1e-17, 1e-5), xlabel=r"$t/\tau$", ylabel="|MF $-$ exact| ($N$ = 1)")
    letter_above(ax, "c")
    from matplotlib.lines import Line2D
    keyc = [Line2D([], [], ls="-", color="0.35", lw=0.9, label=r"$\Delta t_{max}$ = 0.001"),
            Line2D([], [], ls=":", color="0.35", lw=0.9, label=r"$\Delta t_{max}$ = 0.1")]
    hs, ls_ = [], []
    for a in (axs[0], axs[1], axs[2]):
        h, l = a.get_legend_handles_labels()
        hs += h
        ls_ += l
    fig.legend(hs + keyc, ls_ + [k.get_label() for k in keyc], loc="outside lower center", ncol=5)
    png = save(fig, os.path.join(FIGS, "VM2_mf_driven_validation.png"))
    plt.close(fig)
    n1 = d["n1"]
    mx = lambda key: max(abs(fl(r[key])) for r in n1)
    caption(png, "VM2. Driven numerics, beta0 = 0.275, dbeta = 0.1. (a) RK4 over one period (N = 50, tau = 100, from "
            "the static hd-ld state, aligned steps dt = tau/(100 k)) against DOP853 (rtol 1e-12): max error of n1, n2 "
            f"over the phase points; fitted order {sl:.2f}; error of n1 at dt = 0.1: "
            f"{e1[np.argmin(np.abs(dt - 0.1))]:.1e} (M27). (b) N = 6: symmetrised mean-field <n1>(t) and the exact "
            "Floquet <n1>(t) over one period, tau = 30 (solid) and 120 (dotted) (M36). (c) N = 1: |MF - exact| (both "
            "species, dense expm) over one period, tau = 1, 10, 100, orbit iterated to a residual < 1e-15: RK4 with "
            f"dt_max = 0.001 (solid, max {max(mx('diff_n1_dt0.001'), mx('diff_n2_dt0.001')):.0e}, round-off) and with "
            f"the production dt_max = 0.1 (dotted, max {max(mx('diff_n1_dt0.1'), mx('diff_n2_dt0.1')):.0e}, RK4 "
            "truncation) (M28); zeros drawn at 1e-17.")


# =============================================================================
# TM7, TM8, VM3 (step 4)
# =============================================================================

def fronts():
    fr = MF.read_sections(os.path.join(MF.DATA, "MD6_fronts.csv"))["main"]
    out = {}
    for r in fr:
        out.setdefault(r["run"], ([], []))
        out[r["run"]][0].append(fl(r["t"]))
        out[r["run"]][1].append(fl(r["x_f"]))
    return {k: (np.array(a), np.array(b)) for k, (a, b) in out.items()}


def settled_front(x, run=10, lo=6, N=200):
    """Front positions only once the tracker's 'front exists' test has held for `run` consecutive samples
    (user, STOP 4: removes the start-up spikes); earlier samples become nan. A sample counts as a valid front
    if g_k > 0.05 (x_f finite) and the refined position lies inside the C.6 search window, sites lo ... N - 5
    (the start-up samples at t = 332 and 374 refine to x_f < 0, outside the window)."""
    x = np.array(x, float)
    ok = np.isfinite(x) & (x >= lo) & (x <= N - 5)
    out = np.full_like(x, np.nan)
    for j in range(run - 1, len(x)):
        if ok[j - run + 1:j + 1].all():
            out[j - run + 1:] = np.where(ok[j - run + 1:], x[j - run + 1:], np.nan)
            break
    return out


def fig_tm7(plt):
    sp = MF.read_sections(os.path.join(MF.DATA, "TM7_speeds.csv"))
    fr = fronts()
    fig, axs = plt.subplots(1, 2, figsize=(6.4, 2.7), layout="constrained")
    ax = axs[0]
    for r, c in zip(sp["m42"], (mpl_color(0.15), mpl_color(0.55))):
        db = fl(r["dbeta"])
        t, x = fr[f"M42_db{db:g}"]
        x = settled_front(x)
        ax.plot(t, x, "-", color=c, lw=1.2, label=rf"MF front, $\Delta\beta$ = {db:g}")
        t1, t2 = fl(r["t_lo"]), fl(r["t_hi"])
        tt = np.array([t1, t2])
        x0 = np.interp(0.5 * (t1 + t2), t, x)
        V = fl(r["V"])
        ax.plot(tt, x0 + V * (tt - 0.5 * (t1 + t2)), "--", color=c, lw=0.7)
    ax.plot([], [], "--", color="0.3", lw=0.7, label="quasi-static DWT slope V")
    ax.set(xlim=(0, 1800), ylim=(0, 200), xlabel=r"$t$ after the switch", ylabel=r"front position $x_f$ (sites)")
    letter_above(ax, "a")
    ax = axs[1]
    kmc = sp["kmc_d30"]
    kt = np.array([fl(r["tau"]) for r in kmc])
    kv = np.array([fl(r["speed_mean"]) for r in kmc])
    ke = np.array([fl(r["speed_sem"]) for r in kmc])
    for t, v, e in zip(kt, kv, ke):
        ax.fill_between([t - 250, t + 250], v - e, v + e, color=C_KMC, alpha=0.35, lw=0)
    ax.plot(kt, kv, "o", color=C_KMC, mec="k", mew=0.4, ms=5, label=r"KMC D30 ($\Delta\beta$ = 0.1)")
    for r, c, m in zip(sp["m42"], (mpl_color(0.15), mpl_color(0.55)), ("s", "D")):
        db = fl(r["dbeta"])
        ax.axhline(fl(r["V"]), color=c, ls="--", lw=0.7)
        ax.axhline(fl(r["speed"]), color=c, ls="-", lw=1.0)
        q = [x for x in sp["m43"] if fl(x["dbeta"]) == db]
        for x in q:
            v = [float(y) for y in x["speeds"].split()]
            ax.plot([fl(x["tau"])] * len(v), v, m, mfc="none", mec=c, ms=4.5, mew=0.8)
        ax.plot([], [], m, mfc="none", mec=c, ms=4.5, mew=0.8, label=rf"MF D30 per half-period, $\Delta\beta$ = {db:g}")
    ax.plot([], [], "-", color="0.3", lw=1.0, label="MF front speed (a)")
    ax.set(xlim=(1000, 6000), ylim=(0, 0.4), xlabel=r"$\tau$", ylabel="speed (sites per unit time)")
    letter_above(ax, "b")
    h0, l0 = axs[0].get_legend_handles_labels()
    h1, l1 = axs[1].get_legend_handles_labels()
    fig.legend(h0 + h1, l0 + l1, loc="outside lower center", ncol=3)
    png = save(fig, os.path.join(FIGS, "TM7_dwt_shock_speeds.png"))
    plt.close(fig)
    txt = []
    for r in sp["m42"]:
        txt.append(f"dbeta = {fl(r['dbeta']):g}: V = {fl(r['V']):.5f}, MF front {fl(r['speed']):.4f} +- "
                   f"{fl(r['speed_err']):.4f} (window t = {fl(r['t_lo']):g} ... {fl(r['t_hi']):g})")
    for x in sp["m43"]:
        v = [float(y) for y in x["speeds"].split()]
        txt.append(f"MF D30 dbeta = {fl(x['dbeta']):g}, tau = {fl(x['tau']):g} ({x['mf_class']}): "
                   f"{min(v):.3f} ... {max(v):.3f}")
    txt += [f"KMC D30 tau = {t:g}: {v:.3f} +- {e:.3f}" for t, v, e in zip(kt, kv, ke)]
    caption(png, "TM7. Domain-wall speeds, N = 200, beta0 = 0.275. (a) Mean-field species-1 front x_f(t) (C.6 tracker) "
            "after the switch from the static first-half state, dbeta = 0.1 and 0.05 (lines; drawn once the tracker's front test "
            "(g_k > 0.05, refined position inside the search window 6 ... N - 5) has held for 10 consecutive samples, 20 time "
            "units); dashed: the quasi-static "
            "domain-wall slope V = beta1 - alpha1* over the fit window. (b) Speeds against tau: dashed lines V, solid "
            "lines the MF front speed of (a), open markers the D30 estimator (stage-9 code, copied) applied to the "
            "converged MF orbits (one marker per half-period crossing), green markers with bands the KMC D30 values "
            "(stage-9 DR8 files, dbeta = 0.1). " + "; ".join(txt) + ". The MF front obeys the Rankine-Hugoniot speed 1 - rho_L - "
            "rho_R at all times (M43); it is faster than V because the species-1 density behind it is already 0.092 "
            "(not alpha1* of the quasi-static picture), and it accelerates while the HD side relaxes from 0.825 to "
            "0.625. D30 uses fixed rho+/- and also counts bulk density changes, so it differs from the front speed.")


def fig_vm3(plt):
    sp = MF.read_sections(os.path.join(MF.DATA, "TM7_speeds.csv"))
    fr = fronts()
    fig, axs = plt.subplots(1, 2, figsize=(6.4, 2.6), layout="constrained")
    ax = axs[0]
    for r, c in zip(sp["m41"], (mpl_color(0.15), mpl_color(0.55))):
        t, x = fr[f"M41_{r['case']}"]
        V = fl(r["V"])
        ax.plot(t, x, "-", color=c, lw=1.4, label=rf"$(\alpha, \beta)$ = ({r['case'][1:4]}, {r['case'].split('_b')[1]})")
        ax.plot(t, 300.5 + V * t, ":", color="k", lw=0.9)
    ax.plot([], [], ":", color="k", lw=0.9, label=r"exact DW slope $V = \beta - \alpha$")
    ax.set(xlim=(0, 2800), ylim=(0, 600), xlabel=r"$t$", ylabel=r"front position $x_f$ (sites)")
    letter_above(ax, "a")
    ax = axs[1]
    ref = {2000.0: (0.206, 0.010), 5000.0: (0.278, 0.006)}
    for j, r in enumerate(sp["kmc_d30"]):
        t, v, e = fl(r["tau"]), fl(r["speed_mean"]), fl(r["speed_sem"])
        ax.fill_between([t - 300, t], v - e, v + e, color=C_KMC, alpha=0.35, lw=0)
        ax.plot([t - 150], [v], "o", color=C_KMC, mec="k", mew=0.4, ms=5,
                label="copied estimator on DR8" if j == 0 else None)
        v0, e0 = ref[t]
        ax.fill_between([t, t + 300], v0 - e0, v0 + e0, color="0.6", alpha=0.35, lw=0)
        ax.plot([t + 150], [v0], "s", mfc="none", color="k", ms=5, label="stage-9 D30 (report)" if j == 0 else None)
    ax.set(xlim=(1000, 6000), ylim=(0.15, 0.32), xlabel=r"$\tau$", ylabel="D30 speed (sites per unit time)")
    letter_above(ax, "b")
    h0, l0 = axs[0].get_legend_handles_labels()
    h1, l1 = axs[1].get_legend_handles_labels()
    fig.legend(h0 + h1, l0 + l1, loc="outside lower center", ncol=2)
    png = save(fig, os.path.join(FIGS, "VM3_front_tracker_and_D30_check.png"))
    plt.close(fig)
    caption(png, "VM3. (a) One-species lattice mean field (alpha2 = 0), N = 600, step at site 300: front position "
            "x_f(t) of the C.6 tracker (lines) and the exact domain-wall slope V = beta - alpha (dotted); fitted speeds "
            + ", ".join(f"{fl(r['speed']):.7f} for V = {fl(r['V']):+.1f}" for r in sp["m41"]) + " (M41). (b) The "
            "stage-9 D30 estimator, copied verbatim, applied to the DR8 files in place: "
            + ", ".join(f"tau = {fl(r['tau']):g}: {fl(r['speed_mean']):.4f} +- {fl(r['speed_sem']):.4f}"
                        for r in sp["kmc_d30"]) + " against the stage-9 values 0.206 +- 0.010 and 0.278 +- 0.006 (M43a).")


def fig_tm8(plt):
    path = os.path.join(MF.DATA, "TM8_low_tau_Q.csv")
    d = MF.read_sections(path)
    letters, d26, _ = MF.kmc_extrema()
    fig, ax = plt.subplots(figsize=(4.6, 3.0), layout="constrained")
    cols = {100: mpl_color(0.15), 200: mpl_color(0.5), 400: mpl_color(0.8)}
    for N, c in cols.items():
        for ic in ("L", "S"):
            q = [r for r in d["q"] if int(r["N"]) == N and r["ic"] == ic]
            t = np.array([fl(r["tau_over_N"]) for r in q])
            Q = np.array([fl(r["Q_over_N"]) for r in q])
            ok = np.array([r["status"] == "period-tau" for r in q])
            if ic == "L":
                ax.plot(t[ok], Q[ok], "-o", color=c, ms=2.2, lw=1.0, label=f"N = {N}, IC L")
            else:
                ax.plot(t[ok], Q[ok], "o", mfc="none", mec=c, ms=4, mew=0.6, label=f"N = {N}, IC S")
            if (~ok).any():
                ax.plot(t[~ok], Q[~ok], "x", color=c, ms=4, mew=0.8)
    ax.set(xlim=(0.3, 3.3), ylim=(-0.02, 0.62), xlabel=r"$\tau/N$", ylabel=r"$Q/N$")
    top = ax.secondary_xaxis("top")
    top.set_xticks([letters[k][0] for k in sorted(letters)], sorted(letters))
    top.minorticks_off()
    fig.legend(*ax.get_legend_handles_labels(), loc="outside right center", ncol=1)
    png = save(fig, os.path.join(FIGS, "TM8_low_tau_Q_vs_tau_N.png"))
    plt.close(fig)
    feats = d["features"]
    txt = []
    for N in cols:
        w = [f"{fl(r['lo']):g}-{fl(r['hi']):g}" for r in feats if int(r["N"]) == N and r["ic"] == "L" and r["kind"] == "window"]
        m = [f"{fl(r['tau_over_N']):g}" for r in feats if int(r["N"]) == N and r["ic"] == "L" and r["kind"] == "Q_minimum"]
        txt.append(f"N = {N}: following windows (IC L) {', '.join(w) or 'none'}; Q dips at {', '.join(m) or 'none'}")
    osc = d.get("osc", [])
    caption(png, "TM8. Low-tau structure of the mean-field order parameter, dbeta = 0.1, beta0 = 0.275: Q/N against "
            "tau/N (grid step 0.05) for N = 100, 200, 400; IC L filled with line, IC S open, crosses: last period of "
            "not-converged points. Top axis: the KMC spread extrema A-D of [YY] Fig. 4 measured in stage 9 (D23, "
            "N = 200, as tau/N: " + ", ".join(f"{k} {v[0]:.3f}" for k, v in sorted(letters.items())) + "). "
            + "; ".join(txt) + "; oscillating-mode period of the symmetric state " + ", ".join(
                f"N = {r['N']}: {fl(r['T_osc_over_N']):.3f} N" for r in osc) + " (M51; hypothesis only).")


def write_captions():
    path = os.path.join(MF.DATA, "fig_summary_meanfield.txt")
    old = {}
    if os.path.exists(path):
        with open(path, encoding="utf-8") as f:
            for line in f:
                if ": " in line:
                    k, v = line.rstrip("\n").split(": ", 1)
                    old[k] = v
    old.update(CAPTIONS)
    with open(path, "w", encoding="utf-8", newline="\n") as f:
        f.write(f"# fig_meanfield.py {VERSION} (meanfield.py {MF.VERSION}): one line per PNG\n")
        for k in sorted(old):
            f.write(f"{k}: {old[k]}\n")


def main(argv):
    plt = plt_setup()
    step3 = (fig_tm5, fig_tm6, fig_vm2)
    step4 = (fig_tm7, fig_vm3, fig_tm8)
    figs = [fn for fn in (fig_tm1, fig_efgm, fig_tm2, fig_tm3, fig_tm4, fig_vm1) + step3 + step4
            if not argv or fn.__name__[4:].upper() in argv]
    for fn in figs:
        fn(plt)
    write_captions()
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
