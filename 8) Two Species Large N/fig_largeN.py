"""fig_largeN.py - figures of stage 8 (two species, large N): TL1, TL2, TL4, their check
figures, and the verification figures VL1, VL4 (scope of the stage: user, 2026-11-29).

Specification: LARGEN_FIGURES.md (figure standard section 0, TL1, TL2, TL4, VL1, VL4, captions
file) and LARGEN_2SPECIES.md (runs R1, R2, R4, R5, R6, R9 Part C; analysis D.2, D.4, D.5;
readings E.1, E.3; tests F.3, F.4, F.6).

  python fig_largeN.py              all figures, derived CSVs and captions
  python fig_largeN.py --captions   only data/fig_summary_largeN.txt (test L43: regenerate, diff)

Reads the PC run files in data/ (never starts tasep2: NO_RUN) and writes
  figures/TL1_kmc_p_n1n2_N200_YYfig1.png, Ref Figures/YY_fig1_check.png,
  figures/TL2_kmc_shock_profiles_N100_YYfig2.png (+ _report.png), Ref Figures/YY_fig2_check.png,
  figures/TL4_kmc_exact_flip_time_vs_N_b0.15.png, Ref Figures/EFGM-L_fig4_check.png,
  figures/VL1_kmc_vs_exact_largeN_anchors.png, figures/VL4_kmc_vs_exact_cond_profiles_fef_N10.png,
  data/TL1_p_n1n2_N200.csv, data/TL2_cond_N100_b0.2675.csv, data/TL4_flip_time.csv,
  data/VL1_kmc_vs_exact_anchors.csv, data/VL4_cond_fef_N8_N10_b0.2675.csv,
  data/fig_summary_largeN.txt.
Every number in a caption is computed here from the data (no hand-typed numbers, L43); the
published numbers come from the readings of Part E.1 (written into the report before any
comparison) or from the digitised files in Ref Figures/.
Run in the cloud or with a python.org install, not in Spyder's runtime Python.
"""

import csv
import json
import math
import os
import sys

import numpy as np

import largeN as L

VERSION = "1.1"
FIGS = os.path.join(L.HERE, "figures")
REF = os.path.join(L.HERE, "Ref Figures")
CAPTIONS = os.path.join(L.DATA, "fig_summary_largeN.txt")
TL1_CSV = os.path.join(L.DATA, "TL1_p_n1n2_N200.csv")
TL2_CSV = os.path.join(L.DATA, "TL2_cond_N100_b0.2675.csv")
TL4_CSV = os.path.join(L.DATA, "TL4_flip_time.csv")
EFGM_L_FIG4 = os.path.join(L.STAGE5, "Ref Figures", "EFGM-L_fig4.png")   # read in place
# frame of the [EFGM-L] Fig. 4 crop in pixels (left, right, top, bottom) and its axes
# (N 0..170, log10 tau 0..8): measured on the crop from the dark frame lines, checked on the
# published N = 160 dot (pixel 957, 84 -> N = 160.1, log10 tau = 7.83)
EFGM_L_FRAME_PX = (142.5, 1007.5, 71.0, 699.0)
EFGM_L_AXES = (0.0, 170.0, 0.0, 8.0)

# Figure standard (LARGEN_FIGURES section 0, the PRES_RC dict of the earlier stages)
PRES_RC = {"font.size": 9, "axes.labelsize": 10, "xtick.labelsize": 9, "ytick.labelsize": 9,
           "legend.fontsize": 8, "legend.frameon": False, "xtick.direction": "in",
           "ytick.direction": "in", "xtick.top": True, "ytick.right": True,
           "xtick.minor.visible": True, "ytick.minor.visible": True, "axes.linewidth": 0.8,
           "lines.linewidth": 1.2, "savefig.dpi": 300, "figure.dpi": 100,
           "mathtext.fontset": "dejavuserif", "font.family": "DejaVu Serif"}

LETTERS = "abcd"
SMOOTH = 1.5                     # D.2: outline selection on p smoothed by a 1.5-cell Gaussian
LEVELS = (0.75, 0.25)

# ---- [YY] Fig. 1, Part E.1 (crop topology and the vector read-out of the report) ----------------
# number of components (75 %, 25 %) per panel, judged on the crop (not on the path pieces)
YY1_TOPOLOGY = {"a": (1, 1), "b": (1, 1), "c": (1, 2), "d": (1, 1)}
# extents (n1 lo, n1 hi, n2 lo, n2 hi) per level; panel (c) 25 %: the n1 > n2 tip, then its mirror
YY1_EXTENTS = {
    "a": {0.75: [(22, 143, 24, 142)], 0.25: [(28, 92, 27, 91)]},
    "b": {0.75: [(23, 150, 23, 150)], 0.25: [(27, 146, 26, 144)]},
    "c": {0.75: [(20, 158, 20, 156)], 0.25: [(88, 151, 24, 36), (24, 35, 95, 152)]},
    "d": {0.75: [(108, 158, 20, 40)], 0.25: [(134, 152, 25, 34)]},
}
# ---- [YY] Fig. 2, Part E.1 table: x_s at rho = 0.5 on the published (zero-based) abscissa ------
YY2_SET = (30, 40, 45, 50, 55, 60, 65, 70, 80)
YY2_XS_PUBLISHED = {30: 93.1, 40: 75.8, 45: 64.3, 50: 52.9, 55: 41.9, 60: 30.7, 65: 19.2, 70: 8.2}
R2_BETA = 0.2675


# =============================================================================
# Data: R1 panels (TL1) and R2 conditioned profiles (TL2)
# =============================================================================

def panel_groups(runs):
    """Run outputs grouped by panel, in the order of R1_PANELS; also the Run objects."""
    out = L.execute(runs)
    g = {}
    for r in runs:
        g.setdefault((r.b1, r.b2), []).append((r, out[r.name]))
    return [g[pb] for pb in L.R1_PANELS]


def run_info(pairs):
    """Seeds, inits, T, t_warm and events of a list of (Run, output)."""
    return {"seeds": [r.seed for r, _ in pairs], "inits": [r.init for r, _ in pairs],
            "T": L.hval(pairs[0][1], "T"), "t_warm": L.hval(pairs[0][1], "t_warm"),
            "events": float(sum(L.stat(o, "events") for _, o in pairs)),
            "files": [os.path.basename(o["path"]) for _, o in pairs]}


def hpd(p, mass):
    mask, m = L.hpd_region(p, mass, smooth=SMOOTH)
    return {"mask": mask, "mass": m, "comps": L.components(mask)}


def sign_changes(o):
    """Sign changes of m = n1 - n2 along the [series] (zeros skipped)."""
    _, n1, n2 = L.series(o)
    s = np.sign(n1 - n2)
    s = s[s != 0]
    return int(np.sum(s[1:] != s[:-1]))


def asym_record(p, e):
    """Sum |p - p_fold| and rms z of p - p^T over reachable off-diagonal cell pairs (L26)."""
    N = p.shape[0] - 1
    a, b = np.triu_indices(N + 1, 1)
    keep = (a + b <= N) & (np.hypot(e[a, b], e[b, a]) > 0)
    a, b = a[keep], b[keep]
    z = (p[a, b] - p[b, a]) / np.hypot(e[a, b], e[b, a])
    return float(0.5 * np.abs(p - p.T).sum()), float(np.sqrt(np.mean(z ** 2)))


def tl1_data(family="R1"):
    """Per panel: pooled p (mean, block error, seed error), HPD regions, run info and the
    ergodicity record of every run (L26)."""
    runs = L.r1_runs() if family == "R1" else L.l23_runs()
    res = []
    for k, pairs in enumerate(panel_groups(runs)):
        outs = [o for _, o in pairs]
        p, eb, es = L.pooled_p(outs)
        d = {"letter": LETTERS[k], "beta": L.R1_PANELS[k], "p": p, "eb": eb, "es": es,
             "outs": outs, "info": run_info(pairs), "N": int(L.hval(outs[0], "N"))}
        for lev in LEVELS:
            d[lev] = hpd(p, lev)
        d["runs"] = []
        for r, o in pairs:
            pr, er = L.p_matrix(o)
            fold, rmsz = asym_record(pr, er)
            d["runs"].append({"seed": r.seed, "init": r.init, "sign_changes": sign_changes(o),
                              "sum_abs_p_fold": fold, "rms_z_asym": rmsz})
        res.append(d)
    return res


def mean_n(p):
    N = p.shape[0] - 1
    n = np.arange(N + 1)
    return float(n @ p.sum(1)), float(n @ p.sum(0))


# ---- L20 / L21 against Part E.1 -----------------------------------------------------------------

def side(c):
    """+1 if a component lies at n1 > n2 (centre of its box), -1 otherwise."""
    return 1 if (c["n1"][0] + c["n1"][1]) > (c["n2"][0] + c["n2"][1]) else -1


def union_box(comps):
    return (min(c["n1"][0] for c in comps), max(c["n1"][1] for c in comps),
            min(c["n2"][0] for c in comps), max(c["n2"][1] for c in comps))


def topology(d):
    """L20: (ours (n75, n25), published, equal?, location remark)."""
    ours = (len(d[0.75]["comps"]), len(d[0.25]["comps"]))
    pub = YY1_TOPOLOGY[d["letter"]]
    ok = ours == pub
    if d["letter"] == "c" and ours[1] == 2:          # the two tip blobs on opposite sides
        ok = ok and {side(c) for c in d[0.25]["comps"]} == {1, -1}
    if d["letter"] == "d":                           # the single blob at large n1
        ok = ok and all(side(c) == 1 for c in d[0.25]["comps"] + d[0.75]["comps"])
    return ours, pub, ok


def extents(d):
    """L21: list of (level, component label, ours box, published box, max abs difference)."""
    rows = []
    for lev in LEVELS:
        pub = YY1_EXTENTS[d["letter"]][lev]
        comps = d[lev]["comps"]
        if len(pub) == 1:
            pairs = [("", union_box(comps) if comps else None, pub[0])]
        else:                                        # (c) 25 %: match by side of the diagonal
            pairs = []
            for lab, pb, sd in (("n1 > n2 tip", pub[0], 1), ("n2 > n1 tip", pub[1], -1)):
                cs = [c for c in comps if side(c) == sd]
                pairs.append((lab, union_box(cs) if cs else None, pb))
        for lab, ob, pb in pairs:
            diff = max(abs(a - b) for a, b in zip(ob, pb)) if ob else float("inf")
            rows.append((lev, lab, ob, pb, diff))
    return rows


# ---- TL2: conditioned profiles ---------------------------------------------------------------------

def fit_line(x, y, w=None):
    """Weighted least squares y = a + b x; returns (b, sigma_b from the weights, centre x, y)."""
    x, y = np.asarray(x, float), np.asarray(y, float)
    w = np.ones_like(x) if w is None else np.asarray(w, float)
    xc, yc = np.sum(w * x) / w.sum(), np.sum(w * y) / w.sum()
    sxx = np.sum(w * (x - xc) ** 2)
    b = np.sum(w * (x - xc) * (y - yc)) / sxx
    return float(b), float(1 / math.sqrt(sxx)), float(xc), float(yc)


SLOPE_SET = range(45, 61)


def tl2_data():
    """Pooled conditioned profiles (seed-weighted by T P_+), plateaus, x_s, slope, with seed
    scatter (5 independent runs) as the error of every derived number."""
    runs = L.r2_runs()
    out = L.execute(runs)
    outs = [out[r.name] for r in runs]
    cond = L.pooled_cond(outs)
    cps = [L.cond_profiles(o) for o in outs]
    S = len(outs)
    rm, rp = L.plateaus(cond)
    per = []
    for cp in cps:                                   # each seed analysed alone
        cpk = {n: (v[0],) for n, v in cp.items()}
        a, b = L.plateaus(cpk)
        lev = 0.5 * (a + b)
        xs = {n: L.shock_midpoint(cp[n][0], lev) for n in SLOPE_SET if n in cp}
        sl = fit_line(list(xs), list(xs.values()))[0]
        per.append({"rm": a, "rp": b, "level": lev, "xs": xs, "slope": sl,
                    "pred": -1 / (b - a), "xs_all": {n: L.shock_midpoint(cp[n][0], lev) for n in cp}})
    se = lambda v: float(np.std(v, ddof=1) / math.sqrt(len(v)))
    level = 0.5 * (rm + rp)
    xs = {n: L.shock_midpoint(cond[n][0], level) for n in cond if cond[n][4] == S}
    xs_err = {n: se([q["xs_all"][n] for q in per]) for n in xs
              if all(n in q["xs_all"] and np.isfinite(q["xs_all"][n]) for q in per)}
    fitset = [n for n in SLOPE_SET if n in xs_err]
    slope, slope_fit_err, xc, yc = fit_line(fitset, [xs[n] for n in fitset],
                                            [1 / xs_err[n] ** 2 for n in fitset])
    d = {"outs": outs, "cond": cond, "S": S, "rm": rm, "rp": rp, "level": level,
         "rm_err": se([q["rm"] for q in per]), "rp_err": se([q["rp"] for q in per]),
         "xs": xs, "xs_err": xs_err, "slope": slope, "slope_fit_err": slope_fit_err,
         "slope_seed_err": se([q["slope"] for q in per]), "centre": (xc, yc),
         "pred": -1 / (rp - rm), "diff_err": se([q["slope"] - q["pred"] for q in per]),
         "per_seed": per, "info": run_info(list(zip(runs, outs))), "N": int(L.hval(outs[0], "N"))}
    d["pred_err"] = se([q["pred"] for q in per])
    return d


def clean_windows(d, margin=35):
    """n1 (40-70) whose shock is >= margin sites from the left (11-25) / right (76-90) window."""
    left = [n for n in range(40, 71) if d["xs"].get(n, 0) - 25 >= margin]
    right = [n for n in range(40, 71) if 76 - d["xs"].get(n, 999) >= margin]
    return left, right


def clean_pred(d):
    """L14 diagnostic: -1/(rho_+ - rho_-) with plateaus from curves clear of the shock."""
    left, right = clean_windows(d)
    rm = np.mean([d["cond"][n][0][10:25].mean() for n in left])
    rp = np.mean([d["cond"][n][0][75:90].mean() for n in right])
    return float(-1 / (rp - rm))


def entry_range(d, n1s=range(40, 61)):
    v = [d["cond"][n][0][10:25].mean() for n in n1s]
    return f"{min(v):.3f}-{max(v):.3f}"


def published_fig2():
    """{label: (our site i = i_published + 1 at integer sites, rho)} from YY_fig2_digitized.csv,
    linear interpolation of the vector points onto integer published abscissae."""
    raw = {}
    with open(os.path.join(REF, "YY_fig2_digitized.csv")) as f:
        for row in csv.reader(r for r in f if not r.startswith("#")):
            if row[0] == "n1_label":
                continue
            raw.setdefault(int(row[0]), []).append((float(row[1]), float(row[2])))
    res = {}
    for lab, pts in raw.items():
        pts.sort()
        x, y = np.array(pts).T
        k = np.arange(math.ceil(x[0] - 0.05), math.floor(x[-1] + 0.05) + 1)
        res[lab] = (k + 1, np.interp(k, x, y))
    return res


def l15_rms(d):
    """Per published curve: rms(ours - published) with the label read as n1 and as n1 - 1."""
    pub = published_fig2()
    rows = []
    for lab in YY2_SET:
        i, rho = pub[lab]
        r = {}
        for shift in (0, 1):
            n1 = lab - shift
            ours = d["cond"][n1][0][i.astype(int) - 1]
            r[shift] = float(np.sqrt(np.mean((ours - rho) ** 2)))
        rows.append((lab, len(i), r[0], r[1]))
    return rows


def l15_better(rows):
    """The pairing (0: label = n1, 1: label = n1 - 1) with the smaller mean rms."""
    m0, m1 = np.mean([r[2] for r in rows]), np.mean([r[3] for r in rows])
    return (0 if m0 <= m1 else 1), float(m0), float(m1)


# =============================================================================
# TL4: flip time tau(N) at beta = 0.15 (R4, R5; Part D.4; tests L33-L39)
# =============================================================================

EFGM_L_READ_ERR = 0.05       # Part E.3: reading uncertainty of log10 tau
RES_MIN_N = 40               # D.4-3: residence-time estimator at N >= 40 only
FIT_MIN_N = 40               # L39: weighted fit ln tau = a + b N on N >= 40
STRETCH_MIN_N = 20           # L39: stretched exponent y from N >= 20
TAU_RES_FACTOR = 0.5         # D.4-3: tau = tau_res / 2 (symmetric telegraph process)


def arm_tip(outs):
    """|m| (m = n1 - n2) at the maximum of the pooled time-weighted p(|m|) from [p_joint]:
    the tip of the broken-state arm (D.4-3)."""
    p = L.pooled_p(outs)[0]
    a, b = np.indices(p.shape)
    pm = np.bincount(np.abs(a - b).ravel(), weights=p.ravel(), minlength=p.shape[0])
    return int(np.argmax(pm))


def telegraph_switches(t, m, mstar):
    """Two-threshold telegraph signal: state +1 once m >= m*, -1 once m <= -m*; the times at
    which the state changes (first crossing of the opposite threshold)."""
    idx = np.nonzero(np.abs(m) >= mstar)[0]
    s = np.sign(m[idx])
    return t[idx[1:][s[1:] != s[:-1]]]


def tau_residence(ts, ms, mstar, factor=TAU_RES_FACTOR):
    """Estimator 3 (D.4-3): residence times = intervals between successive switches (the
    censored first and last residences of every run dropped), pooled over runs;
    tau = factor * mean, factor = 1/2 (C(t) = exp(-2 t / tau_res)). Error: scatter of the
    residence times / sqrt(number). Returns (tau, err, residences, switches per run)."""
    res, nsw = [], []
    for t, m in zip(ts, ms):
        s = telegraph_switches(t, m, mstar)
        nsw.append(int(s.size))
        res.extend(np.diff(s))
    res = np.asarray(res, float)
    if res.size < 2:
        return float("nan"), float("nan"), int(res.size), nsw
    return (factor * res.mean(), factor * res.std(ddof=1) / math.sqrt(res.size), int(res.size), nsw)


def flip_point(N):
    """Estimator 1 (stationary ACF, D.4-1) from the R4 series at one N, the fit-window and
    resolution records (L35-L37) and, at N >= 20, the telegraph flips; estimator 3 at N >= 40.
    Blocks of 20 tau_guess (fixed before the runs, Part C)."""
    runs = L.r4_runs((N,))
    out = L.execute(runs)
    outs = [out[r.name] for r in runs]
    ts, ms = [], []
    for o in outs:
        t, n1, n2 = L.series(o)
        ts.append(t)
        ms.append(n1 - n2)
    dt = ts[0][1] - ts[0][0]
    tg = L.tau_guess(N)
    blk = int(round(20 * tg / dt))
    tau, err, B, npts = L.tau_acf(ms, dt, blk)
    tau2, err2 = L.tau_acf(ms, dt, blk, hi=0.2, lo=0.02)[:2]
    d = {"N": N, "tau": tau, "err": err, "B": B, "npts": npts, "dt": dt, "tg": tg,
         "blk_t": blk * dt, "T": L.hval(outs[0], "T"), "S": len(outs), "tau2": tau2, "err2": err2,
         "seeds": [r.seed for r in runs], "inits": [r.init for r in runs],
         "events": float(sum(L.stat(o, "events") for o in outs)),
         "files": [os.path.basename(o["path"]) for o in outs],
         "sign_changes": [int(np.sum(np.diff(np.sign(m[m != 0])) != 0)) for m in ms]}
    if N >= 20:
        tip = arm_tip(outs)
        d["tip"], d["mstar"] = tip, tip / 2
        d["switches"] = [int(telegraph_switches(t, m, tip / 2).size) for t, m in zip(ts, ms)]
        if N >= RES_MIN_N:
            d["res"] = tau_residence(ts, ms, tip / 2)
    return d


def ens_point(N):
    """Estimator 2 (ensemble decay from all1, [EFGM-L] method, D.4-2) from the R5 ensemble file.
    Returns (tau, err, runs, header)."""
    t, curves, hd = L.read_r5_ensemble(N)
    tau, err, n = L.tau_ensemble(curves, t - t[0])
    return tau, err, n, hd


def wlin(x, y, s):
    """Weighted straight line y = a + b x; returns (a, b, cov, chi2)."""
    w = 1 / np.asarray(s, float) ** 2
    A = np.vstack([np.ones_like(x), x]).T
    cov = np.linalg.inv(A.T @ (w[:, None] * A))
    a, b = cov @ (A.T @ (w * y))
    return float(a), float(b), cov, float(np.sum(w * (y - a - b * x) ** 2))


def stretched_fit(N, lt, s, ys=np.arange(0.20, 2.0001, 0.001)):
    """ln tau = a + c N^y, weighted: y on a grid, (a, c) linear for each y; y at the chi^2
    minimum, 1-sigma interval from chi^2 <= chi2_min + 1 (profile likelihood).
    Returns (y, y_lo, y_hi, chi2_min, dof)."""
    c2 = np.array([wlin(N.astype(float) ** y, lt, s)[3] for y in ys])
    k = int(np.argmin(c2))
    inside = ys[c2 <= c2[k] + 1]
    return float(ys[k]), float(inside.min()), float(inside.max()), float(c2[k]), N.size - 3


def tl4_data():
    """Everything TL4, its check figure, its csv and the tests L33-L39 need."""
    te = L.tau_exact()
    Ns = list(L.R4_SMALL) + list(L.R4_LARGE)
    pts = {N: flip_point(N) for N in Ns}
    ens = {N: ens_point(N) for N in sorted(set(L.R5_NS) | set(L.R5_LARGE))}
    Nl = np.array([N for N in Ns if N >= FIT_MIN_N])
    lt = np.log([pts[N]["tau"] for N in Nl])
    sl = np.array([pts[N]["err"] / pts[N]["tau"] for N in Nl])
    a, b, cov, c2 = wlin(Nl.astype(float), lt, sl)
    Ns_ = np.array([N for N in Ns if N >= STRETCH_MIN_N])
    lts = np.log([pts[N]["tau"] for N in Ns_])
    sls = np.array([pts[N]["err"] / pts[N]["tau"] for N in Ns_])
    return {"exact": te, "pts": pts, "ens": ens, "Ns": Ns,
            "fit": {"N": Nl, "a": a, "b": b, "a_err": math.sqrt(cov[0, 0]),
                    "b_err": math.sqrt(cov[1, 1]), "chi2": c2, "dof": Nl.size - 2},
            "stretch": stretched_fit(Ns_, lts, sls),
            "stretch_lo": stretched_fit(Ns_[Ns_ <= 80], lts[Ns_ <= 80], sls[Ns_ <= 80]),
            "stretch_hi": stretched_fit(Ns_[Ns_ >= 40], lts[Ns_ >= 40], sls[Ns_ >= 40])}


def l38_rows(d):
    """L38: log10 tau vs the [EFGM-L] Fig. 4 readings (Part E.3) at N = 5, 10, 20, 40, 80, 160.
    Ours: KMC estimator 1 where R4 ran, else the exact stage-5 value (N = 5), else none."""
    rows = []
    for N, ref in sorted(L.EFGM_L_LOG10_TAU.items()):
        if N in d["pts"]:
            p = d["pts"][N]
            rows.append((N, "KMC tau_ACF", math.log10(p["tau"]), p["err"] / p["tau"] / math.log(10), ref))
        elif N in d["exact"]:
            rows.append((N, "exact (no KMC run)", math.log10(d["exact"][N]), 0.0, ref))
        else:
            rows.append((N, "not run", float("nan"), float("nan"), ref))
    return rows


# =============================================================================
# VL1 (R6) and VL4 (R9): verification against exact results (figures only, no new runs)
# =============================================================================

VL4_BETA = 0.2675


def vl1_data():
    """(a) J_KMC / J_exact - 1 per N: beta = 1 line (J1, J2 vs (N+1)/(2(2N+1))) and alpha2 = 0
    (J1 vs Derrida); (b) rho1(i) at N = 200, alpha2 = 0, beta1 = 0.275 vs the Derrida profile.
    Errors: block errors (as tests L5, L6), seed scatter kept for the caption."""
    out = L.execute(L.r6_runs())
    g = {}
    for r in L.r6_runs():
        g.setdefault(("beta1" if r.b1 == 1.0 else "alpha2_0", r.N), []).append((r, out[r.name]))
    t1 = L.exact1()
    rows = []
    for (key, N), pairs in sorted(g.items(), key=lambda kv: (kv[0][0], kv[0][1])):
        outs = [o for _, o in pairs]
        Jex = (N + 1) / (2 * (2 * N + 1)) if key == "beta1" else float(t1.current(N, 1.0, 0.275))
        for sp in (("J1_exit", "J2_exit") if key == "beta1" else ("J1_exit",)):
            m, eb, es = L.pooled_scalar(outs, sp)
            rows.append({"sys": key, "N": N, "J": sp[:2], "Jex": Jex, "m": float(m), "eb": float(eb),
                         "es": float(es), "S": len(outs), "files": [os.path.basename(o["path"]) for o in outs],
                         "T": L.hval(outs[0], "T"), "t_warm": L.hval(outs[0], "t_warm"),
                         "seeds": [r.seed for r, _ in pairs]})
    outs200 = [o for _, o in g[("alpha2_0", 200)]]
    (r1, e1b, e1s), _ = L.pooled_profile(outs200)
    rex = np.asarray(t1.density_profile(200, 1.0, 0.275), float)
    return {"rows": rows, "prof": (r1, e1b, e1s), "rex": rex,
            "prof_files": [os.path.basename(o["path"]) for o in outs200]}


def vl1_sites(N=200, every=5, edge=10):
    """Marker sites of VL1 (b): every 5th site plus all of the first and last 10 (1-based)."""
    return np.array(sorted(set(range(every, N + 1, every)) | set(range(1, edge + 1))
                           | set(range(N - edge + 1, N + 1))))


def vl4_data():
    """(a) conditioned profiles at N = 10, beta = 0.2675 (P_+ >= 1e-3): KMC pooled over the 40
    R9 seeds vs exact from the stage-5 P(c); (b) f_N(d) at N = 8, 10 (same beta), parity-paired,
    KMC error by seed scatter (as the L29 T^2)."""
    runs = [r for r in L.r9_runs() if r.b1 == VL4_BETA]
    out = L.execute(runs)
    g = {}
    for r in runs:
        g.setdefault(r.N, []).append(out[r.name])
    res = {"cond": {}, "fef": {}, "files": {N: [os.path.basename(o["path"]) for o in g[N]] for N in g},
           "S": {N: len(g[N]) for N in g}, "T": L.hval(g[10][0], "T"),
           "t_warm": L.hval(g[10][0], "t_warm"), "seeds": {N: [int(L.hval(o, "seed")) for o in g[N]] for N in g}}
    ex = L.exact_static(10, VL4_BETA)
    pc = L.pooled_cond(g[10])
    for n1, (mu, pplus) in L.exact_cond(ex["P"], 10).items():
        if pplus >= 1e-3 and n1 in pc:
            res["cond"][n1] = (mu, pc[n1][0], pc[n1][2], pplus)
    for N in (8, 10):
        pex = L.exact_static(N, VL4_BETA)["p_joint"]
        X = np.array([L.paired(L.p_of_m(L.p_matrix(o)[0]), N)[1] for o in g[N]])
        d, Pex = L.paired(L.p_of_m(pex), N)
        Pk = L.paired(L.p_of_m(L.pooled_p(g[N])[0]), N)[1]
        eP = X.std(0, ddof=1) / math.sqrt(X.shape[0])
        fk, fe = L.free_energy(Pk, N, eP)
        res["fef"][N] = (d, L.free_energy(Pex, N), fk, fe)
        res["zP"] = res.get("zP", {})
        res["zP"][N] = (Pk - Pex) / eP          # per bin on P_N (unshifted), seed scatter
    return res


# =============================================================================
# Derived data files (Part G): pooled p and conditioned profiles
# =============================================================================

def csv_header(f, info, what, extra=()):
    f.write(f"# {what}\n# written by fig_largeN.py {VERSION} (largeN.py {L.VERSION})\n")
    f.write(f"# T = {info['T']:g} per seed; t_warm = {info['t_warm']:g}; seeds {info['seeds']}; "
            f"inits {info['inits']}\n")
    for line in extra:
        f.write(f"# {line}\n")
    f.write("# pooled run files: " + ", ".join(info["files"]) + "\n")


def write_tl1_csv(data):
    with open(TL1_CSV, "w", newline="\n") as f:
        f.write("# TL1: pooled p(n1, n2), N = 200, alpha1 = alpha2 = delta = gamma1 = gamma2 = 1; "
                "cells with p > 0 only; err_blocks / err_seeds as largeN.pool; p_fold only for "
                "symmetric panels; in75 / in25 = cell of the outline region (selection on p "
                "smoothed by 1.5 cells, Part D.2)\n")
        for d in data:
            csv_header(f, d["info"], f"panel ({d['letter']}): beta1 = {d['beta'][0]:g}, "
                       f"beta2 = {d['beta'][1]:g}; enclosed 75 %: {d[0.75]['mass']:.4f}, "
                       f"25 %: {d[0.25]['mass']:.4f}")
        f.write("panel,beta1,beta2,n1,n2,p,err_blocks,err_seeds,p_fold,in75,in25\n")
        for d in data:
            p, sym = d["p"], d["beta"][0] == d["beta"][1]
            pf = 0.5 * (p + p.T)
            for a, b in zip(*np.nonzero(p > 0)):
                f.write(f"{d['letter']},{d['beta'][0]:g},{d['beta'][1]:g},{a},{b},{p[a, b]:.10e},"
                        f"{d['eb'][a, b]:.4e},{d['es'][a, b]:.4e},"
                        f"{(f'{pf[a, b]:.10e}' if sym else '')},{int(d[0.75]['mask'][a, b])},"
                        f"{int(d[0.25]['mask'][a, b])}\n")


def write_tl2_csv(d):
    with open(TL2_CSV, "w", newline="\n") as f:
        f.write("# TL2: rho_{n1}(i) = <[tau_i = 1] | n1, n1 > n2>, N = 100, beta1 = beta2 = 0.2675, "
                "alpha1 = alpha2 = delta = gamma1 = gamma2 = 1; seeds pooled with weights T P_+(n1)\n")
        csv_header(f, d["info"], "R2, --cond", [
            f"rho_minus = {d['rm']:.6f} +- {d['rm_err']:.6f}, rho_plus = {d['rp']:.6f} +- "
            f"{d['rp_err']:.6f} (sites 11-25 / 76-90, n1 = 45-60, seed scatter)",
            f"x_s level = {d['level']:.6f}; slope dx_s/dn1 (n1 = 45-60) = {d['slope']:.5f} +- "
            f"{d['slope_seed_err']:.5f} (seed scatter)"])
        f.write("n1,i,rho,err_blocks,err_seeds,P_plus,n_seeds\n")
        for n1 in sorted(d["cond"]):
            m, eb, es, pp, ns = d["cond"][n1]
            for i in range(d["N"]):
                f.write(f"{n1},{i + 1},{float(m[i])!r},{eb[i]:.3e},{float(es[i])!r},{pp:.6e},{ns}\n")


def write_tl4_csv(d):
    f_, s = d["fit"], d["stretch"]
    with open(TL4_CSV, "w", newline="\n") as f:
        f.write(f"# TL4: flip time tau(N) at beta1 = beta2 = {L.BETA_FLIP}, alpha1 = alpha2 = delta = "
                f"gamma1 = gamma2 = 1; tau = 1 / (slowest CP-odd rate), time in units of the inverse "
                f"hop rate\n# written by fig_largeN.py {VERSION} (largeN.py {L.VERSION})\n")
        f.write("# tau_exact: stage 5 F7_flip_time.csv (read in place); tau_acf: estimator 1 (R4 "
                "[series], blocks of 20 tau_guess, jackknife over blocks); tau_ens: estimator 2 (R5 "
                "ensemble from all1, bootstrap over runs); tau_res_half: estimator 3 (two-threshold "
                "telegraph at +-m*, m* = arm_tip / 2, tau = mean residence / 2, error scatter / "
                "sqrt(n)); efgm_l_log10: [EFGM-L] Fig. 4 reading +-0.05 (Part E.3)\n")
        f.write(f"# L39: ln tau = a + b N (weighted, N >= {FIT_MIN_N}): a = {float(f_['a'])!r} +- "
                f"{f_['a_err']:.5f}, b = {float(f_['b'])!r} +- {f_['b_err']:.6f}, chi2 = {f_['chi2']:.2f} / "
                f"{f_['dof']}; ln tau = a + c N^y (N >= {STRETCH_MIN_N}): y = {s[0]:.3f} "
                f"[{s[1]:.3f}, {s[2]:.3f}], chi2 = {s[3]:.2f} / {s[4]}\n")
        f.write("# pooled run files (R4): " + ", ".join(x for p in d["pts"].values() for x in p["files"])
                + "\n# R5 ensemble files: " + ", ".join(os.path.basename(L.ensemble_path(N))
                                                        for N in d["ens"]) + "\n")
        f.write("N,tau_exact,tau_acf,err_acf,tau_acf_win2,err_acf_win2,blocks,block_len_over_tau,"
                "T_per_seed,seeds,T_total_over_tau,sign_changes_min,sign_changes_max,arm_tip,m_star,"
                "switches_min,switches_max,tau_ens,err_ens,ens_runs,tau_res_half,err_res_half,"
                "residences,efgm_l_log10\n")
        allN = sorted(set(d["pts"]) | set(d["ens"]) | set(d["exact"]) | set(L.EFGM_L_LOG10_TAU))
        for N in allN:
            p, e = d["pts"].get(N), d["ens"].get(N)
            r = p.get("res") if p else None
            cells = [N, repr(float(d["exact"][N])) if N in d["exact"] else ""]
            if p:
                cells += [repr(float(p["tau"])), repr(float(p["err"])), f"{p['tau2']:.6g}", f"{p['err2']:.3g}",
                          p["B"], f"{p['blk_t'] / p['tau']:.2f}", f"{p['T']:.6g}", p["S"],
                          f"{p['S'] * p['T'] / p['tau']:.0f}", min(p["sign_changes"]),
                          max(p["sign_changes"])]
                cells += ([p["tip"], f"{p['mstar']:g}", min(p["switches"]), max(p["switches"])]
                          if "tip" in p else [""] * 4)
            else:
                cells += [""] * 15
            cells += [repr(float(e[0])), repr(float(e[1])), e[2]] if e else [""] * 3
            cells += [repr(float(r[0])), repr(float(r[1])), r[2]] if r else [""] * 3
            cells += [f"{L.EFGM_L_LOG10_TAU[N]:.2f}" if N in L.EFGM_L_LOG10_TAU else ""]
            f.write(",".join(str(c) for c in cells) + "\n")


VL1_CSV = os.path.join(L.DATA, "VL1_kmc_vs_exact_anchors.csv")
VL4_CSV = os.path.join(L.DATA, "VL4_cond_fef_N8_N10_b0.2675.csv")


def write_vl1_csv(d):
    with open(VL1_CSV, "w", newline="\n") as f:
        f.write("# VL1: R6 currents vs exact (beta = 1 line: (N+1)/(2(2N+1)); alpha2 = 0, beta1 = 0.275: "
                "Derrida, tasep1_exact.current) and rho1(i) at N = 200, alpha2 = 0 vs "
                "tasep1_exact.density_profile; alpha1 = delta = gamma = 1\n")
        f.write(f"# written by fig_largeN.py {VERSION} (largeN.py {L.VERSION}); seeds pooled with "
                f"weights T; err_blocks / err_seeds as largeN.pool\n")
        f.write("# pooled run files: " + ", ".join(x for r in d["rows"] if r["J"] == "J1" for x in r["files"])
                + "\n")
        f.write("section,system,N,quantity,kmc,err_blocks,err_seeds,exact,rel_dev,rel_err_blocks\n")
        for r in d["rows"]:
            f.write(f"J,{r['sys']},{r['N']},{r['J']},{r['m']:.10f},{r['eb']:.3e},{r['es']:.3e},"
                    f"{r['Jex']:.10f},{r['m'] / r['Jex'] - 1:.4e},{r['eb'] / r['Jex']:.3e}\n")
        r1, eb, es = d["prof"]
        for i in range(r1.size):
            f.write(f"rho1,alpha2_0,200,site {i + 1},{r1[i]:.10f},{eb[i]:.3e},{es[i]:.3e},"
                    f"{d['rex'][i]:.10f},{r1[i] - d['rex'][i]:+.4e},\n")


def write_vl4_csv(d):
    with open(VL4_CSV, "w", newline="\n") as f:
        f.write(f"# VL4: R9 (40 seeds per N) at beta1 = beta2 = {VL4_BETA}, alpha1 = alpha2 = delta = gamma1 = "
                "gamma2 = 1 vs the stage-5 exact solution: conditioned profiles at N = 10 (P_+ >= 1e-3) and "
                "f_N(d) at N = 8, 10 (parity-paired, f = -(1/N) ln P shifted to min 0; KMC error by seed "
                "scatter)\n")
        f.write(f"# written by fig_largeN.py {VERSION} (largeN.py {L.VERSION})\n")
        f.write("# pooled run files: " + ", ".join(x for N in sorted(d["files"]) for x in d["files"][N]) + "\n")
        f.write("section,N,n1_or_d,i,kmc,err_seeds,exact,P_plus\n")
        for n1, (mu, m, es, pp) in sorted(d["cond"].items()):
            for i in range(mu.size):
                f.write(f"cond,10,{n1},{i + 1},{m[i]:.10f},{es[i]:.3e},{mu[i]:.10f},{pp:.6e}\n")
        for N, (dd, fx, fk, fe) in sorted(d["fef"].items()):
            for k in range(dd.size):
                f.write(f"fef,{N},{dd[k]:.6f},,{fk[k]:.8f},{fe[k]:.3e},{fx[k]:.8f},\n")


# =============================================================================
# Figures
# =============================================================================

def plt_setup():
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    plt.rcParams.update(PRES_RC)
    return plt


def outline(ax, mask, ls, lw=1.0, halo=True, color="k"):
    from matplotlib import patheffects as pe
    N = mask.shape[0] - 1
    n = np.arange(N + 1)
    cs = ax.contour(n, n, mask.T.astype(float), [0.5], colors=color, linestyles=ls, linewidths=lw)
    if halo:
        cs.set(path_effects=[pe.withStroke(linewidth=lw + 1.8, foreground="w"), pe.Normal()])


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


def letter_above(ax, k):
    """Panel letter above the top-left corner of the frame (clear of the tick labels)."""
    ax.text(0.0, 1.025, f"({k})", transform=ax.transAxes, ha="left", va="bottom", fontsize=10)


def letter(ax, k, dx=-0.02):
    ax.text(dx, 1.02, f"({k})", transform=ax.transAxes, ha="right", va="bottom", fontsize=10)


def fig_tl1(data):
    plt = plt_setup()
    from matplotlib.colors import Normalize
    N = data[0]["N"]
    fig, axs = plt.subplots(2, 2, figsize=(4.6, 4.1))
    fig.subplots_adjust(left=0.14, right=0.83, bottom=0.12, top=0.93, wspace=0.2, hspace=0.16)
    reach = np.add.outer(np.arange(N + 1), np.arange(N + 1)) <= N
    norm = Normalize(0, 1)
    for k, d in enumerate(data):
        ax = axs.flat[k]
        img = np.ma.masked_where(~reach, d["p"] / d["p"].max())
        im = ax.imshow(img.T, origin="lower", extent=(-0.5, N + 0.5, -0.5, N + 0.5),
                       cmap="viridis", norm=norm, interpolation="nearest")
        outline(ax, d[0.75]["mask"], "--")
        outline(ax, d[0.25]["mask"], "-")
        square_axes(ax, N, k % 2 == 0, k >= 2)
        letter_above(ax, d["letter"])
    cax = fig.add_axes([0.85, 0.12, 0.025, 0.81])
    cb = fig.colorbar(im, cax=cax)
    cb.set_label(r"$p(n_1,n_2)\,/\,p_{\max}$ (dimensionless, per panel)")
    cb.ax.tick_params(direction="in")
    os.makedirs(FIGS, exist_ok=True)
    path = os.path.join(FIGS, "TL1_kmc_p_n1n2_N200_YYfig1.png")
    fig.savefig(path)
    plt.close(fig)
    return path


def yy1_paths():
    with open(os.path.join(REF, "YY_fig1_contours_digitized.json")) as f:
        return json.load(f)["panels"]


def fig_yy1_check(data):
    plt = plt_setup()
    from matplotlib.lines import Line2D
    N = data[0]["N"]
    pub = yy1_paths()
    crop = plt.imread(os.path.join(REF, "YY_fig1.png"))
    fig = plt.figure(figsize=(7.2, 4.6))
    axs = [fig.add_axes([0.08 + 0.228 * k, 0.5, 0.2, 0.4]) for k in range(4)]
    for k, d in enumerate(data):
        ax = axs[k]
        for pth in pub[d["letter"]]["paths"]:
            x, y = np.array(pth["pts"]).T
            ax.plot(x, y, color="0.55", lw=0.8, ls="--" if pth["level"] == "75" else ":")
        outline(ax, d[0.75]["mask"], "--", halo=False)
        outline(ax, d[0.25]["mask"], "-", halo=False)
        square_axes(ax, N, k == 0, True)
        letter(ax, d["letter"], dx=-0.06)
    fig.legend(handles=[Line2D([], [], color="k", ls="--", lw=1), Line2D([], [], color="k", lw=1),
                        Line2D([], [], color="0.55", ls="--", lw=0.8),
                        Line2D([], [], color="0.55", ls=":", lw=0.8)],
               labels=["ours 75 %", "ours 25 %", "[YY] 75 %", "[YY] 25 %"], loc="upper center",
               bbox_to_anchor=(0.5, 0.425), ncol=4, fontsize=8, handlelength=2.4)    # below the panels
    axc = fig.add_axes([0.06, 0.0, 0.88, 0.38])
    axc.imshow(crop)
    axc.set_axis_off()
    path = os.path.join(REF, "YY_fig1_check.png")
    fig.savefig(path)
    plt.close(fig)
    return path


def nine_colors():
    import matplotlib
    cmap = matplotlib.colormaps["viridis"]
    return {n: cmap(0.9 * k / (len(YY2_SET) - 1)) for k, n in enumerate(YY2_SET)}


def draw_profiles(ax, d, n1s=YY2_SET, band=True):
    cols = nine_colors()
    i = np.arange(1, d["N"] + 1)
    for k, n in enumerate(n1s):
        m, eb, es, _, _ = d["cond"][n]
        c = cols[n] if n in cols else "k"
        if band:
            ax.fill_between(i, m - es, m + es, color=c, alpha=0.25, lw=0)
        ax.plot(i, m, color=c, lw=1.1, ls="-" if k % 2 == 0 else "--")
    ax.set_xlim(0, d["N"])
    ax.set_ylim(0.2, 0.9)
    ax.set_xlabel(r"site $i$")
    ax.set_ylabel(r"$\rho_{n_1}(i)$ (dimensionless)")


def n1_colorbar(fig, cax):
    import matplotlib as mpl
    from matplotlib.colors import BoundaryNorm, ListedColormap
    cols = nine_colors()
    cmap = ListedColormap([cols[n] for n in YY2_SET])
    bnd = np.arange(len(YY2_SET) + 1) - 0.5
    cb = fig.colorbar(mpl.cm.ScalarMappable(BoundaryNorm(bnd, cmap.N), cmap), cax=cax,
                      ticks=np.arange(len(YY2_SET)))
    cb.ax.set_yticklabels([str(n) for n in YY2_SET])
    cb.ax.minorticks_off()
    cb.ax.tick_params(direction="in", length=0)
    cb.set_label(r"$n_1$ (particles)")


def panel_b(ax, d):
    n = np.array(sorted(n for n in d["xs_err"] if 5 <= d["xs"][n] <= 95))
    x, e = np.array([d["xs"][k] for k in n]), np.array([d["xs_err"][k] for k in n])
    ax.fill_between(n, x - e, x + e, color=mpl_color(0.25), alpha=0.25, lw=0)
    ax.plot(n, x, "o", ms=3.2, mfc=mpl_color(0.25), mec="w", mew=0.4)
    xc, yc = d["centre"]
    nn = np.array([n.min(), n.max()])
    ax.plot(nn, yc + d["pred"] * (nn - xc), color="k", lw=0.8)
    pk = sorted(YY2_XS_PUBLISHED)
    # published label read as n1 - 1 (L15, user 2026-11-29); published abscissa + 1 = our site
    ax.plot([k - 1 for k in pk], [YY2_XS_PUBLISHED[k] + 1 for k in pk], "s", ms=4.5, mfc="none",
            mec="0.35", mew=0.9)
    ax.set_xlabel(r"$n_1$ (particles)")
    ax.set_ylabel(r"$x_s$ (site)")
    ax.set_ylim(0, d["N"])


def mpl_color(v):
    import matplotlib
    return matplotlib.colormaps["viridis"](v)


def fig_tl2(d):
    plt = plt_setup()
    os.makedirs(FIGS, exist_ok=True)
    fig = plt.figure(figsize=(4.4, 3.4))
    ax = fig.add_axes([0.15, 0.15, 0.62, 0.8])
    draw_profiles(ax, d)
    n1_colorbar(fig, fig.add_axes([0.8, 0.15, 0.03, 0.8]))
    slide = os.path.join(FIGS, "TL2_kmc_shock_profiles_N100_YYfig2.png")
    fig.savefig(slide)
    plt.close(fig)
    fig = plt.figure(figsize=(7.0, 3.0))
    ax = fig.add_axes([0.08, 0.16, 0.38, 0.76])
    draw_profiles(ax, d)
    letter(ax, "a")
    n1_colorbar(fig, fig.add_axes([0.47, 0.16, 0.018, 0.76]))
    ax2 = fig.add_axes([0.66, 0.16, 0.31, 0.76])
    panel_b(ax2, d)
    letter(ax2, "b")
    report = os.path.join(FIGS, "TL2_kmc_shock_profiles_N100_YYfig2_report.png")
    fig.savefig(report)
    plt.close(fig)
    return slide, report


def fig_yy2_check(d, rows):
    plt = plt_setup()
    better = l15_better(rows)[0]
    pub = published_fig2()
    shifts = (0, 1) if better == 1 else (0,)
    fig = plt.figure(figsize=(3.6 * len(shifts) + 0.8, 3.3))
    w = 0.78 / len(shifts)
    cols = nine_colors()
    for k, sh in enumerate(shifts):
        ax = fig.add_axes([0.1 + k * (w + 0.04), 0.15, w - 0.04, 0.75])
        for j, lab in enumerate(YY2_SET):
            m = d["cond"][lab - sh][0]
            ax.plot(np.arange(1, d["N"] + 1), m, color=cols[lab], lw=1.0, ls="-" if j % 2 == 0 else "--")
            i, rho = pub[lab]
            ax.plot(i, rho, color="0.45", lw=0.7, ls=(0, (3, 2)))
        ax.set_xlim(0, d["N"])
        ax.set_ylim(0.2, 0.9)
        ax.set_xlabel(r"site $i$")
        if k == 0:
            ax.set_ylabel(r"$\rho_{n_1}(i)$ (dimensionless)")
        else:
            ax.set_yticklabels([])
        ax.set_title(r"label $n_1$" if sh == 0 else r"label $n_1-1$", fontsize=9)
    n1_colorbar(fig, fig.add_axes([0.9, 0.15, 0.02, 0.75]))
    path = os.path.join(REF, "YY_fig2_check.png")
    fig.savefig(path)
    plt.close(fig)
    return path


TL4_DX = 0.4      # display offset in N of the ensemble (-) and residence (+) markers, N > 12 (caption)
TL4_NSMALL = 12   # N <= 12: no offsets, smaller KMC markers, exact line drawn on top
TL4_STYLE = {"acf": 0.25, "ens": 0.55, "res": 0.78}     # viridis positions


def tl4_series(d):
    """Arrays for the TL4 markers: (N, value, error) per estimator; exact; [EFGM-L]."""
    pts, ens = d["pts"], d["ens"]
    acf = np.array([(N, pts[N]["tau"], pts[N]["err"]) for N in d["Ns"]])
    en = np.array([(N, *ens[N][:2]) for N in sorted(ens)])
    rs = np.array([(N, *pts[N]["res"][:2]) for N in d["Ns"] if "res" in pts[N]])
    ex = np.array(sorted(d["exact"].items()))
    ef = np.array(sorted(L.EFGM_L_LOG10_TAU.items()))
    return acf, en, rs, ex, ef


def fig_tl4(d):
    plt = plt_setup()
    os.makedirs(FIGS, exist_ok=True)
    acf, en, rs, ex, ef = tl4_series(d)
    ef = ef[ef[:, 0] <= 130]
    fig = plt.figure(figsize=(6.6, 3.4))
    ax = fig.add_axes([0.105, 0.15, 0.535, 0.81])
    ax.set_yscale("log")
    c = {k: mpl_color(v) for k, v in TL4_STYLE.items()}
    sm = TL4_NSMALL
    ax.plot(ex[:, 0], ex[:, 1], "-", color="k", lw=1.1, zorder=7,
            label="exact (stage 5), $N = 4$-$12$")
    ax.fill_between(acf[:, 0], acf[:, 1] - acf[:, 2], acf[:, 1] + acf[:, 2], color=c["acf"],
                    alpha=0.25, lw=0, zorder=1)
    from matplotlib.patches import Rectangle
    for arr, sg, key in ((en, -1, "ens"), (rs, 1, "res")):     # +-1 sigma boxes
        for n, v, e in arr:
            dx, w = (0.0, 0.8) if n <= sm else (sg * TL4_DX, 1.6)
            ax.add_patch(Rectangle((n + dx - w / 2, v - e), w, 2 * e, color=c[key], alpha=0.25, lw=0,
                                   zorder=1))
    lo, hi_ = acf[:, 0] <= sm, acf[:, 0] > sm
    ax.plot(acf[lo, 0], acf[lo, 1], "o", ms=3.6, mfc=c["acf"], mec="w", mew=0.4, zorder=4)
    ax.plot(acf[hi_, 0], acf[hi_, 1], "o", ms=5.5, mfc=c["acf"], mec="w", mew=0.6, zorder=4,
            label=r"KMC, stationary autocorrelation")
    lo, hi_ = en[:, 0] <= sm, en[:, 0] > sm
    ax.plot(en[lo, 0], en[lo, 1], "s", ms=3.4, mfc="none", mec=c["ens"], mew=0.8, zorder=5)
    ax.plot(en[hi_, 0] - TL4_DX, en[hi_, 1], "s", ms=4.6, mfc="none", mec=c["ens"], mew=1.0, zorder=5,
            label=r"KMC, ensemble decay from all-1")
    if rs.size:
        ax.plot(rs[:, 0] + TL4_DX, rs[:, 1], "^", ms=5.0, mfc="none", mec=c["res"], mew=1.0,
                zorder=5, label=r"KMC, residence time $\tau_{\rm res}/2$")
    hi = 10 ** (ef[:, 1] + EFGM_L_READ_ERR)     # +-0.05 reading: smaller than the marker
    ax.plot(ef[:, 0], 10 ** ef[:, 1], "D", ms=7.0, mfc="none", mec="0.35", mew=0.9, zorder=3,
            label="[EFGM-L] Fig. 4 (read)")
    f_ = d["fit"]
    nn = np.array([f_["N"].min(), f_["N"].max()], float)
    ax.plot(nn, np.exp(f_["a"] + f_["b"] * nn), "--", color="k", lw=0.8, zorder=2,
            label=r"fit $\ln\tau = a + bN$, $N \geq %d$" % FIT_MIN_N)
    ax.set_xlim(0, 130)
    ylo = min(ex[:, 1].min(), acf[:, 1].min()) / 2
    yhi = max(acf[:, 1].max(), hi.max()) * 2
    ax.set_ylim(ylo, yhi)
    ax.set_xlabel(r"system size $N$ (sites)")
    ax.set_ylabel(r"flip time $\tau$ (inverse hop rate)")
    ax.legend(loc="center left", bbox_to_anchor=(1.03, 0.5), handlelength=1.6, borderaxespad=0.0)
    path = os.path.join(FIGS, "TL4_kmc_exact_flip_time_vs_N_b0.15.png")
    fig.savefig(path)
    plt.close(fig)
    return path


def fig_efgml4_check(d):
    """Ours on the [EFGM-L] Fig. 4 crop, on an axis identical to theirs (N 0..170, log10 tau 0..8)."""
    plt = plt_setup()
    img = plt.imread(EFGM_L_FIG4)
    H, W = img.shape[:2]
    l, r, t, b = EFGM_L_FRAME_PX
    dpi_img = 200.0
    wi, hi_ = W / dpi_img, H / dpi_img
    extra = 2.9
    fig = plt.figure(figsize=(wi + extra, hi_))
    fx = wi / (wi + extra)
    axi = fig.add_axes([0, 0, fx, 1])
    axi.imshow(img, interpolation="none")
    axi.set_axis_off()
    ax = fig.add_axes([fx * l / W, 1 - b / H, fx * (r - l) / W, (b - t) / H])
    ax.set_xlim(*EFGM_L_AXES[:2])
    ax.set_ylim(*EFGM_L_AXES[2:])
    ax.patch.set_alpha(0)
    ax.set_axis_off()
    acf, en, rs, ex, ef = tl4_series(d)
    c = {k: mpl_color(v) for k, v in TL4_STYLE.items()}
    hs = []
    hs += ax.plot(ex[:, 0], np.log10(ex[:, 1]), "-", color=mpl_color(0.55), lw=1.0,
                  label="exact (stage 5), N = 4-12")
    hs += ax.plot(acf[:, 0], np.log10(acf[:, 1]), "o", ms=4.5, mfc=c["acf"], mec="w", mew=0.5,
                  label="KMC, stationary autocorrelation")
    hs += ax.plot(en[:, 0], np.log10(en[:, 1]), "s", ms=4.5, mfc="none", mec=c["ens"], mew=1.0,
                  label="KMC, ensemble decay")
    if rs.size:
        hs += ax.plot(rs[:, 0], np.log10(rs[:, 1]), "^", ms=5.0, mfc="none", mec=mpl_color(0.7),
                      mew=1.0, label=r"KMC, $\tau_{\rm res}/2$")
    fig.legend(handles=hs, loc="center left", bbox_to_anchor=(fx + 0.01, 0.55), frameon=False,
               fontsize=9)
    path = os.path.join(REF, "EFGM-L_fig4_check.png")
    fig.savefig(path, dpi=dpi_img)
    plt.close(fig)
    return path


VL1_OFF = {("beta1", "J1"): 0.96, ("beta1", "J2"): 1.0, ("alpha2_0", "J1"): 1.04}   # display x-offsets


def fig_vl1(d):
    plt = plt_setup()
    os.makedirs(FIGS, exist_ok=True)
    from matplotlib.patches import Rectangle
    fig = plt.figure(figsize=(7.0, 3.2))
    ax = fig.add_axes([0.09, 0.15, 0.37, 0.70])
    ax.axhline(0, color="k", lw=0.6, zorder=1)
    sty = {("beta1", "J1"): ("o", mpl_color(0.2), mpl_color(0.2), r"$\beta = 1$: $J_1$"),
           ("beta1", "J2"): ("o", mpl_color(0.2), "none", r"$\beta = 1$: $J_2$"),
           ("alpha2_0", "J1"): ("s", mpl_color(0.6), mpl_color(0.6), r"$\alpha_2 = 0$: $J_1$")}
    for key, (mk, ec, fc, lab) in sty.items():
        rr = [r for r in d["rows"] if (r["sys"], r["J"]) == key]
        x = np.array([r["N"] for r in rr], float) * VL1_OFF[key]
        y = 1e4 * np.array([r["m"] / r["Jex"] - 1 for r in rr])
        e = 1e4 * np.array([r["eb"] / r["Jex"] for r in rr])
        for xx, yy, ee in zip(x, y, e):        # +-1 sigma boxes (independent points, not joined)
            ax.add_patch(Rectangle((xx / 1.025, yy - ee), xx * (1.025 - 1 / 1.025), 2 * ee,
                                   color=ec, alpha=0.22, lw=0, zorder=2))
        ax.plot(x, y, mk, ms=5, mfc=fc if fc != "none" else "w", mec=ec if fc == "none" else "w",
                mew=1.0 if fc == "none" else 0.6, zorder=4, label=lab)
    ax.set_xscale("log")
    ax.set_xticks([50, 100, 200, 400])
    ax.set_xticklabels(["50", "100", "200", "400"])
    ax.minorticks_off()
    ax.tick_params(which="both", direction="in", top=True, right=True)
    ax.set_xlim(40, 500)
    ylim = 1e4 * max(abs(r["m"] / r["Jex"] - 1) + r["eb"] / r["Jex"] for r in d["rows"]) * 1.15
    ax.set_ylim(-ylim, ylim)
    ax.set_xlabel(r"system size $N$ (sites)")
    ax.set_ylabel(r"$10^4\,(J_{\rm KMC}/J_{\rm exact} - 1)$ (dimensionless)")
    ax.legend(loc="lower left", ncol=3, handletextpad=0.2, columnspacing=0.8,
              bbox_to_anchor=(0.0, 1.01), borderaxespad=0.0)
    letter(ax, "a")
    ax2 = fig.add_axes([0.61, 0.15, 0.37, 0.70])
    r1, eb, es = d["prof"]
    i = np.arange(1, r1.size + 1)
    ax2.plot(i, d["rex"], "-", color="k", lw=0.9, zorder=2, label="exact (Derrida)")
    k = vl1_sites(r1.size) - 1
    c = mpl_color(0.6)
    ax2.fill_between(i[k], r1[k] - eb[k], r1[k] + eb[k], color=c, alpha=0.25, lw=0, zorder=1)
    ax2.plot(i[k], r1[k], "o", ms=3.6, mfc=c, mec="w", mew=0.5, zorder=4, label="KMC")
    ax2.set_xlim(0, r1.size + 4)
    lo, hi = min(r1.min(), d["rex"].min()), max(r1.max(), d["rex"].max())
    ax2.set_ylim(lo - 0.05 * (hi - lo), hi + 0.05 * (hi - lo))
    ax2.set_xlabel(r"site $i$")
    ax2.set_ylabel(r"$\rho_1(i)$ (dimensionless)")
    ax2.legend(loc="lower left", ncol=2, handletextpad=0.3, columnspacing=1.0,
               bbox_to_anchor=(0.0, 1.01), borderaxespad=0.0)
    letter(ax2, "b")
    path = os.path.join(FIGS, "VL1_kmc_vs_exact_largeN_anchors.png")
    fig.savefig(path)
    plt.close(fig)
    return path


def fig_vl4(d):
    plt = plt_setup()
    import matplotlib
    os.makedirs(FIGS, exist_ok=True)
    fig = plt.figure(figsize=(7.0, 3.4))
    ax = fig.add_axes([0.08, 0.14, 0.36, 0.70])
    n1s = sorted(d["cond"])
    cmap = matplotlib.colormaps["viridis"]
    for k, n1 in enumerate(n1s):
        mu, m, es, _ = d["cond"][n1]
        c = cmap(0.9 * k / max(1, len(n1s) - 1))
        i = np.arange(1, mu.size + 1)
        ax.plot(i, m, "o", ms=3.8, mfc=c, mec="w", mew=0.5, zorder=3)
        ax.plot(i, mu, "-", color="k", lw=0.6, zorder=5)
    from matplotlib.lines import Line2D
    ax.legend(handles=[Line2D([], [], color="k", lw=0.6, label="exact (stage 5)"),
                       Line2D([], [], ls="none", marker="o", ms=3.8, mfc=cmap(0.45), mec="w", mew=0.5,
                              label=r"KMC (colour: $n_1$)")],
              loc="lower left", ncol=2, handletextpad=0.3, columnspacing=1.0,
              bbox_to_anchor=(0.0, 1.01), borderaxespad=0.0)
    ax.set_xlim(0.5, 10.5)
    ax.set_xticks(range(1, 11))
    ax.minorticks_off()
    ax.tick_params(which="both", direction="in", top=True, right=True)
    ax.set_ylim(-0.03, 1.03)
    ax.set_xlabel(r"site $i$")
    ax.set_ylabel(r"$\rho_{n_1}(i)$ (dimensionless)")
    letter(ax, "a")
    from matplotlib.colors import BoundaryNorm, ListedColormap
    cax = fig.add_axes([0.455, 0.14, 0.015, 0.70])
    cm = ListedColormap([cmap(0.9 * k / max(1, len(n1s) - 1)) for k in range(len(n1s))])
    cb = fig.colorbar(matplotlib.cm.ScalarMappable(BoundaryNorm(np.arange(len(n1s) + 1) - 0.5, cm.N), cm),
                      cax=cax, ticks=np.arange(len(n1s)))
    cb.ax.set_yticklabels([str(n) for n in n1s])
    cb.ax.minorticks_off()
    cb.ax.tick_params(direction="in", length=0)
    cb.set_label(r"$n_1$ (particles)")
    ax2 = fig.add_axes([0.63, 0.14, 0.35, 0.70])
    for N, mk, cv in ((8, "s", 0.6), (10, "o", 0.2)):
        dd, fx, fk, fe = d["fef"][N]
        c = mpl_color(cv)
        ax2.plot(dd, fx, "-" if N == 10 else "--", color=c, lw=0.9, zorder=2, label=f"exact, $N = {N}$")
        ax2.fill_between(dd, fk - fe, fk + fe, color=c, alpha=0.25, lw=0, zorder=1)
        ax2.plot(dd, fk, mk, ms=4.0, mfc=c, mec="w", mew=0.5, zorder=4, label=f"KMC, $N = {N}$")
    ax2.set_xlabel(r"$d = (n_1 - n_2)/N$ (dimensionless)")
    ax2.set_ylabel(r"$f_N(d)$ (dimensionless)")
    fmax = max(np.nanmax(v[1]) for v in d["fef"].values())
    ax2.set_ylim(-0.03 * fmax, 1.08 * fmax)
    ax2.set_xlim(-1.02, 1.02)
    ax2.legend(loc="lower left", ncol=2, columnspacing=0.8, handlelength=1.6, handletextpad=0.3,
               bbox_to_anchor=(0.0, 1.01), borderaxespad=0.0)
    letter(ax2, "b")
    path = os.path.join(FIGS, "VL4_kmc_vs_exact_cond_profiles_fef_N10.png")
    fig.savefig(path)
    plt.close(fig)
    return path


# =============================================================================
# Captions (data/fig_summary_largeN.txt), every number from the data
# =============================================================================

def fmt_box(b):
    return f"n1 {b[0]}..{b[1]}, n2 {b[2]}..{b[3]}" if b else "none"


LEV_NAME = {0.75: "75 %", 0.25: "25 %"}


def corner_sentence(data, topo, data23):
    """User wording (2026-11-29) for the panels whose topology differs from [YY] (L20)."""
    diff = []
    for d, t, d23 in zip(data, topo, data23):
        if t[2]:
            continue
        for k, lev in enumerate((0.75, 0.25)):
            if t[0][k] != t[1][k]:
                what = {(2, 1): "two arms vs one band" if lev == 0.25 else "split at the corner"}.get(
                    (t[0][k], t[1][k]), f"{t[0][k]} components vs {t[1][k]}")
                if lev == 0.75 and t[0][k] == 2:
                    what = "split at the corner"
                same = len(d23[lev]["comps"]) == t[0][k]
                diff.append((f"({d['letter']}) {LEV_NAME[lev]} region {what}", same))
    if not diff:
        return ""
    stable = all(x[1] for x in diff)
    return ("our distribution is slightly more broken at the corner than [YY]: "
            + ", ".join(x[0] for x in diff)
            + ("; unchanged on doubling the run length (L23)" if stable else
               "; NOT stable on doubling the run length (L23)")
            + ". Possible cause, unverified: contouring of a coarser or smoothed histogram in [YY]; ")


def tl1_captions(data, data23):
    N = data[0]["N"]
    seeds = "; ".join(f"({d['letter']}) {min(d['info']['seeds'])}-{max(d['info']['seeds'])}" for d in data)
    ev = sum(d["info"]["events"] for d in data)
    info = data[0]["info"]
    masses = "; ".join(f"({d['letter']}) {d[0.75]['mass']:.4f} / {d[0.25]['mass']:.4f}" for d in data)
    pmax = "; ".join(f"({d['letter']}) {d['p'].max():.3e}" for d in data)
    erg = "; ".join(f"({d['letter']}) sign changes of n1 - n2 per run " +
                    ", ".join(str(r["sign_changes"]) for r in d["runs"]) +
                    ", sum|p - p_fold| per run " + ", ".join(f"{r['sum_abs_p_fold']:.3f}" for r in d["runs"])
                    for d in data if d["beta"][0] == d["beta"][1])
    topo = [topology(d) for d in data]
    ext = {d["letter"]: extents(d) for d in data}
    worst = max(r[4] for rows in ext.values() for r in rows)
    n_ext = sum(len(rows) for rows in ext.values())
    n_out = sum(r[4] > 10 for rows in ext.values() for r in rows)
    topo_txt = ("same topology as [YY] in all four panels" if all(t[2] for t in topo) else
                "topology differs from [YY] in panel(s) " + ", ".join(
                    f"({d['letter']}) ours {t[0]} vs {t[1]} components (75 %, 25 %)"
                    for d, t in zip(data, topo) if not t[2]))
    comp_txt = "; ".join(f"({d['letter']}) " + ", ".join(f"{int(lev * 100)} %: {len(d[lev]['comps'])}"
                                                         for lev in LEVELS) for d in data)
    n1m, n2m = mean_n(data[3]["p"])
    common = (f"N = {N}; alpha1 = alpha2 = delta = gamma1 = gamma2 = 1; (a) beta1 = beta2 = 0.285, "
              f"(b) 0.275, (c) 0.265, (d) (beta1, beta2) = (0.265, 0.285); KMC (tasep2, BKL), "
              f"{len(info['seeds'])} seeds per panel ({seeds}; inits {', '.join(info['inits'])}), "
              f"T = {info['T']:.3g} per seed after t_warm = {info['t_warm']:.3g}, "
              f"{ev:.3e} events in all")
    cap1 = (f"caption TL1_kmc_p_n1n2_N200_YYfig1.png: time-weighted joint distribution p(n1, n2) "
            f"(heat map, viridis, normalised to its maximum in each panel because the panels differ "
            f"in peak height; p_max {pmax}; white: n1 + n2 > N) with the highest-probability "
            f"regions (dashed 75 %, solid 25 %; cells taken in order of decreasing p smoothed by a "
            f"1.5-cell Gaussian, outline selection only; enclosed unsmoothed masses 75 % / 25 %: "
            f"{masses}); {common}; symmetric panels unfolded, ergodicity record (L26): {erg}; "
            f"panel (d) is not folded, <n1> = {n1m:.2f}, <n2> = {n2m:.2f}; seeds pooled with weights "
            f"T, errors from seed scatter and blocks (both in {os.path.basename(TL1_CSV)}); "
            f"components {comp_txt}; L20: {topo_txt}; L21: largest extent difference from the [YY] "
            f"contours {worst} particles (tolerance 10; {n_out} of {n_ext} extents outside); "
            + corner_sentence(data, topo, data23)
            + (f"observed: as beta decreases the 25 % region moves from the corner (a) to the "
               f"arms (b) and to the two arm tips (c), the two symmetry-related broken states; "
               if len(data[0][0.25]["comps"]) == 1 and topology(data[2])[0][1] == 2 else "")
            + (f"in (d) species 1, which exits more slowly, is the majority; " if n1m > n2m else "")
            + f"data {os.path.basename(TL1_CSV)}")
    ext_txt = "; ".join(f"({k}) " + ", ".join(
        f"{int(lev * 100)} %{(' ' + lab) if lab else ''}: ours {fmt_box(ob)} vs [YY] {fmt_box(pb)} "
        f"(max diff {df})" for lev, lab, ob, pb, df in rows) for k, rows in ext.items())
    cap2 = (f"caption YY_fig1_check.png: our highest-probability outlines (black, dashed 75 %, solid "
            f"25 %) over the [YY] Fig. 1 contours read from the vector paths of Article.pdf "
            f"(grey, dashed 75 %, dotted 25 %; YY_fig1_contours_digitized.json), crop YY_fig1.png "
            f"below; {common}; extents (L21) {ext_txt}; L20: {topo_txt}")
    return [cap1, cap2]


def tl2_captions(d, rows):
    info = d["info"]
    better, m0, m1 = l15_better(rows)
    rms_txt = ", ".join(f"{lab}: {r0:.4f} / {r1:.4f}" for lab, _, r0, r1 in rows)
    lab_txt = "n1 - 1" if better == 1 else "n1"
    worst = max(r[2 + better] for r in rows)
    sums = ", ".join(f"{n}: {d['cond'][n][0].sum():.10g}" for n in YY2_SET)
    common = (f"N = {d['N']}; alpha1 = alpha2 = delta = gamma1 = gamma2 = 1, beta1 = beta2 = "
              f"{R2_BETA:g}; KMC (tasep2 --cond), {d['S']} seeds {min(info['seeds'])}-"
              f"{max(info['seeds'])} (inits {', '.join(info['inits'])}), T = {info['T']:.3g} per seed "
              f"after t_warm = {info['t_warm']:.3g}, {info['events']:.3e} events")
    cond_def = ("rho_n1(i) = time-weighted <[tau_i = 1] | n1, n1 > n2> (one arm of the boomerang), "
                "seeds pooled with weights T P_+(n1)")
    plate = (f"plateaus rho_- = {d['rm']:.4f} +- {d['rm_err']:.4f} (sites 11-25) and rho_+ = "
             f"{d['rp']:.4f} +- {d['rp_err']:.4f} (sites 76-90), n1 = 45-60, seed scatter; "
             f"rho_+ - (1 - beta) = {d['rp'] - (1 - R2_BETA):+.4f} +- {d['rp_err']:.4f}, rho_- - beta = "
             f"{d['rm'] - R2_BETA:+.4f} +- {d['rm_err']:.4f} (L13)")
    slope = (f"shock slope dx_s/dn1 = {d['slope']:.3f} +- {d['slope_seed_err']:.3f} (weighted fit, "
             f"n1 = 45-60, error by seed scatter) vs -1/(rho_+ - rho_-) = {d['pred']:.3f} +- "
             f"{d['pred_err']:.3f} with the plateau windows above, and {clean_pred(d):.3f} with plateaus "
             f"only from curves whose shock is >= 35 sites from the window (a diagnostic chosen after "
             f"seeing the data); L14 reported, not tested: the prediction assumes plateau densities "
             f"independent of the shock position, but the entry-side plateau (sites 11-25) drifts with "
             f"n1 ({entry_range(d, range(40, 56))} over n1 = 40-55, {entry_range(d, SLOPE_SET)} over "
             f"the fit range n1 = 45-60, where the shock approaches the window)")
    l15 = (f"L15 rms(ours - [YY]) per curve, label read as n1 / as n1 - 1: {rms_txt}; mean "
           f"{m0:.4f} / {m1:.4f}; better pairing: label = {lab_txt} (largest rms {worst:.4f}); every "
           f"complete published curve sums to n1 - 1 (Part E.1), ours sum to n1 exactly ({sums}); "
           f"the published abscissa is zero-based, published i + 1 = our i")
    caps = []
    for fn, what in (("TL2_kmc_shock_profiles_N100_YYfig2.png",
                      "conditioned profiles rho_n1(i) for n1 = 30, 40, 45, 50, 55, 60, 65, 70, 80 "
                      "(viridis dark to light, alternating solid / dashed; shaded +-1 sigma, seed scatter)"),
                     ("TL2_kmc_shock_profiles_N100_YYfig2_report.png",
                      "(a) as the slide version; (b) shock midpoint x_s(n1) (crossing of (rho_- + "
                      "rho_+)/2, linear interpolation) for every n1 with 5 <= x_s <= 95 (markers, "
                      "shaded +-1 sigma seed scatter), line of slope -1/(rho_+ - rho_-) through the "
                      "weighted centre of n1 = 45-60, open grey squares: [YY] x_s at rho = 0.5 from "
                      "Part E.1 plotted at published abscissa + 1 and at n1 = printed label - 1 (the "
                      "pairing L15 finds)")):
        caps.append(f"caption {fn}: {what}; {cond_def}; {common}; {plate}; {slope}; {l15}; data "
                    f"{os.path.basename(TL2_CSV)}")
    caps.append(f"caption YY_fig2_check.png: our nine conditioned profiles (viridis lines) with the "
                f"[YY] Fig. 2 curves read from the vector paths (thin grey dashed, YY_fig2_digitized.csv,"
                f" published i + 1 = our i); left panel: published label taken as n1"
                + ("; right panel: label taken as n1 - 1 (L15 finds it fits better)" if better == 1
                   else "") + f"; {common}; {l15}")
    return caps


def tl4_captions(d):
    pts, ens, te = d["pts"], d["ens"], d["exact"]
    small = [N for N in d["Ns"] if N in te]
    large = [N for N in d["Ns"] if N not in te]
    rel_s = [100 * pts[N]["err"] / pts[N]["tau"] for N in small]
    rel_l = [100 * pts[N]["err"] / pts[N]["tau"] for N in large]
    z = [(pts[N]["tau"] - te[N]) / pts[N]["err"] for N in small]
    ze = [(ens[N][0] - te[N]) / ens[N][1] for N in ens if N in te]
    f_, s, s1, s2 = d["fit"], d["stretch"], d["stretch_lo"], d["stretch_hi"]
    rel_all = rel_s + rel_l + [100 * e[1] / e[0] for e in ens.values()] + [
        100 * pts[N]["res"][1] / pts[N]["res"][0] for N in large if "res" in pts[N]]
    band_txt = ("KMC +-1 sigma: shaded band joined across N for (1), shaded boxes for (2) and (3), "
                "hidden behind the marker where smaller than it (relative errors {:.1f}-{:.1f} %)"
                .format(min(rel_all), max(rel_all)))
    runs = "; ".join(
        f"N = {N}: {pts[N]['S']} seeds {min(pts[N]['seeds'])}-{max(pts[N]['seeds'])} x T = "
        f"{pts[N]['T'] / pts[N]['tg']:.0f} tau_guess ({pts[N]['S'] * pts[N]['T'] / pts[N]['tau']:.0f} "
        f"measured tau in all), " + (f"{min(pts[N]['switches'])}-{max(pts[N]['switches'])} flips per seed"
                                     if "switches" in pts[N] else
                                     f"{min(pts[N]['sign_changes'])}-{max(pts[N]['sign_changes'])} sign "
                                     f"changes of m per seed") for N in d["Ns"])
    ens_txt = "; ".join(f"N = {N}: {e[2]} runs" for N, e in ens.items())
    res_txt = "; ".join(f"N = {N}: m* = {pts[N]['mstar']:g} (arm tip |m| = {pts[N]['tip']}), "
                        f"{pts[N]['res'][2]} residences" for N in large if "res" in pts[N])
    agree = (f"L33: KMC autocorrelation vs exact at N = {', '.join(map(str, small))}: z = "
             + ", ".join(f"{x:+.2f}" for x in z) + "; ensemble decay vs exact at N = "
             + ", ".join(str(N) for N in ens if N in te) + ": z = " + ", ".join(f"{x:+.2f}" for x in ze))
    l34 = []
    for N in large:
        if "res" in pts[N] and N in ens:
            a, ea = pts[N]["tau"], pts[N]["err"]
            b_, eb = ens[N][:2]
            r_, er = pts[N]["res"][:2]
            l34.append(f"N = {N}: ACF {a:.4g} +- {ea:.2g}, ensemble {b_:.4g} +- {eb:.2g}, tau_res/2 "
                       f"{r_:.4g} +- {er:.2g} (tau_res / tau_ACF = {2 * r_ / a:.3f})")
    l38 = "; ".join(f"N = {N}: {v:.3f} ({src}) vs {ref:.2f}" for N, src, v, _, ref in l38_rows(d)
                    if np.isfinite(v))
    exp_ok = f_["chi2"] <= f_["dof"] + 3 * math.sqrt(2 * f_["dof"])
    meaning = ("interpretation: at finite N the stationary state is exactly CP-symmetric (the exact "
               "solution of stage 5), but the time to restore the symmetry grows "
               + (f"exponentially with N over N = {f_['N'].min()}-{f_['N'].max()} (fit chi2 "
                  f"{f_['chi2']:.1f} / {f_['dof']})" if exp_ok else
                  f"steeply with N, though not as a single exponential over N = {f_['N'].min()}-"
                  f"{f_['N'].max()} (fit chi2 {f_['chi2']:.1f} / {f_['dof']})")
               + ", so for N -> infinity the broken state is permanent (an extrapolation beyond "
               f"N = {max(large)})")
    beta = ("why beta = 0.15 and not 0.275: it is the published point with exact and [EFGM-L] anchors; "
            "at 0.275 flips at N = 200 are frequent (TK3: 1626 sign changes in T = 2e7), which is why "
            "[YY] can drive the system there")
    common = (f"beta1 = beta2 = {L.BETA_FLIP}, alpha1 = alpha2 = delta = gamma1 = gamma2 = 1; tau = 1 / "
              f"(slowest CP-odd relaxation rate), time in units of the inverse hop rate; all three "
              f"estimators measure it because m = n1 - n2 is CP-odd: (1) stationary autocorrelation "
              f"C(t) = <m(0) m(t)> / <m^2> (mean not subtracted), ln C fitted on C = 0.3..0.05, where the "
              f"slowest odd mode dominates, error by jackknife over blocks of 20 tau_guess; (2) ensemble "
              f"decay <m(t)> / <m(0)> from all-1 starts ([EFGM-L] method), same window, bootstrap over "
              f"runs ({ens_txt}); (3) N >= {RES_MIN_N}: two-threshold telegraph signal at +-m*, m* = half "
              f"the arm-tip |m| of p(|m|), tau = mean residence / 2 because a symmetric telegraph "
              f"process decorrelates as exp(-2 t / tau_res) ({res_txt}); KMC (tasep2, BKL), R4: {runs}; "
              f"t_warm = 20 tau_guess; tau_guess = exact tau (N <= 12) or the [EFGM-L] readings "
              f"interpolated in log10 (N >= 20); "
              f"{sum(p['events'] for p in pts.values()):.3e} events in R4")
    fit = (f"L39: weighted fit ln tau = a + b N over N = {f_['N'].min()}-{f_['N'].max()}: b = "
           f"{f_['b']:.5f} +- {f_['b_err']:.5f} per site, a = {f_['a']:.3f} +- {f_['a_err']:.3f}, chi2 = "
           f"{f_['chi2']:.1f} / {f_['dof']}; stretched exponential ln tau = a + c N^y: y = {s[0]:.3f} "
           f"(1 sigma {s[1]:.3f}-{s[2]:.3f}, chi2 = {s[3]:.1f} / {s[4]}) over N = {STRETCH_MIN_N}-"
           f"{max(large)}; over N = 20-80: y = {s1[0]:.3f} ({s1[1]:.3f}-{s1[2]:.3f}), over N = "
           f"40-{max(large)}: y = {s2[0]:.3f} ({s2[1]:.3f}-{s2[2]:.3f}); [EFGM-L] reported an effective "
           f"exponent y drifting upward with N ([L2S] L39)")
    prec = (f"precision of tau_ACF at N <= 12: 3-7 % expected for the R4 run length of 10^4 tau per seed "
            f"(L33 correction), measured {min(rel_s):.1f}-{max(rel_s):.1f} % ("
            f"limited by the noise of C(t) near the lower window end C = 0.05, precision ~ 1/sqrt(T), "
            f"accepted by the user), {min(rel_l):.1f}-{max(rel_l):.1f} % at N >= 20")
    cap = (f"caption TL4_kmc_exact_flip_time_vs_N_b0.15.png: flip time tau against N; exact (stage 5, "
           f"N = 4-12): black line, drawn over the KMC markers; KMC estimator (1): white-rimmed "
           f"circles; (2): open squares; (3): open triangles; KMC markers are smaller at N <= {TL4_NSMALL}, "
           f"where all markers sit at their true N; at N > {TL4_NSMALL} (2) is drawn {TL4_DX:g} to the left "
           f"and (3) {TL4_DX:g} to the right of its N (display offsets only); [EFGM-L] Fig. 4 readings (Part E.3): open grey diamonds, reading "
           f"uncertainty +-{EFGM_L_READ_ERR} in log10 smaller than the marker; dashed: the L39 fit over its range; {band_txt}; {common}; "
           f"{prec}; {agree}; L34: {'; '.join(l34)}; L38 log10 tau: {l38}; {fit}; {meaning}; {beta}; "
           f"data {os.path.basename(TL4_CSV)}")
    cap2 = (f"caption EFGM-L_fig4_check.png: our tau(N) as log10 tau on the [EFGM-L] Fig. 4 crop "
            f"(5) Two-Species TASEP Exact/Ref Figures/EFGM-L_fig4.png, read in place), axes registered "
            f"on the frame (N 0-170, log10 tau 0-8; frame pixels {EFGM_L_FRAME_PX}); exact line (teal), "
            f"KMC circles (1), squares (2), triangles (3) at their true N; their curve and dots in black; "
            f"L38: {l38}; {common}")
    return [cap, cap2]


def vl_captions(d1, d4):
    rows = d1["rows"]
    zb = [(r["m"] - r["Jex"]) / r["eb"] for r in rows if r["sys"] == "beta1"]
    za = [(r["m"] - r["Jex"]) / r["eb"] for r in rows if r["sys"] == "alpha2_0"]
    jt = "; ".join(f"{'beta = 1' if r['sys'] == 'beta1' else 'alpha2 = 0'} N = {r['N']} {r['J']}: "
                   f"{r['m'] / r['Jex'] - 1:+.2e} +- {r['eb'] / r['Jex']:.1e} (seeds {r['S']}, seed-scatter "
                   f"error {r['es'] / r['Jex']:.1e})" for r in rows)
    r1, eb, es = d1["prof"]
    k = vl1_sites(r1.size) - 1
    zp = (r1[k] - d1["rex"][k]) / eb[k]
    r0 = rows[0]
    cap1 = (f"caption VL1_kmc_vs_exact_largeN_anchors.png: (a) relative deviation of the KMC exit "
            f"currents from exact results against N: beta = 1 line (alpha1 = alpha2 = delta = gamma1 = "
            f"gamma2 = 1, beta1 = beta2 = 1; J1 filled, J2 open circles; exact J = (N+1)/(2(2N+1))) and "
            f"the alpha2 = 0 reduction (alpha1 = 1, beta1 = 0.275; squares; exact one-species TASEP, "
            f"Derrida et al., tasep1_exact.current); shaded boxes +-1 sigma (block errors); markers "
            f"drawn at N x 0.96 (J1, beta = 1) and N x 1.04 (alpha2 = 0) for legibility, J2 at N; {jt}; "
            f"beta = 1: chi2 = {sum(z * z for z in zb):.1f} over {len(zb)} currents, alpha2 = 0: z = "
            + ", ".join(f"{z:+.2f}" for z in za)
            + f"; T = {r0['T']:.3g} per seed after t_warm = {r0['t_warm']:.3g} (N = 400, alpha2 = 0: "
            f"{max(r['S'] for r in rows)} seeds pooled); (b) rho1(i) at N = 200, alpha2 = 0, beta1 = 0.275 "
            f"(high-density phase, bulk 1 - beta1 = 0.725): exact profile (line, tasep1_exact."
            f"density_profile), KMC every 5th site and all of the first and last 10 sites (markers; "
            f"+-1 sigma band narrower than the markers, largest block error {eb.max():.1e}); over the "
            f"{k.size} plotted sites z = (KMC - exact)/sigma_blocks has rms {math.sqrt(np.mean(zp ** 2)):.2f} "
            f"and max |z| {np.max(np.abs(zp)):.2f}; tests L5, L6 (T^2 on 30 site groups) in "
            f"test_report_largeN.md; data {os.path.basename(VL1_CSV)}")
    zc = np.concatenate([(m - mu)[es > 0] / es[es > 0] for mu, m, es, _ in d4["cond"].values()])
    fz = {N: z[np.isfinite(z)] for N, z in d4["zP"].items()}
    n1s = sorted(d4["cond"])
    cap4 = (f"caption VL4_kmc_vs_exact_cond_profiles_fef_N10.png: the large-N analysis functions of "
            f"largeN.py applied to small-N KMC data and compared with the stage-5 exact solution; "
            f"beta1 = beta2 = {VL4_BETA}, alpha1 = alpha2 = delta = gamma1 = gamma2 = 1; KMC R9, "
            f"{d4['S'][10]} seeds per N (in {min(d4['seeds'][8])}-{max(d4['seeds'][8])} at N = 8, "
            f"in {min(d4['seeds'][10])}-{max(d4['seeds'][10])} at N = 10), T = {d4['T']:.3g} per seed after "
            f"t_warm = {d4['t_warm']:.3g}; (a) conditioned profiles rho_n1(i) = <[tau_i = 1] | n1, n1 > n2> "
            f"at N = 10 for every n1 with P_+(n1) >= 1e-3 (n1 = {n1s[0]}-{n1s[-1]}; exact: thin black lines "
            f"from P(c); KMC: markers coloured by n1, viridis, colour bar); (b) f_N(d) = -(1/N) ln P_N(d), parity-paired bins, shifted to "
            f"min 0, N = 8 (dashed, squares) and 10 (solid, circles); KMC errors by seed scatter "
            f"(sigma_f = sigma_P / (N P), the error of the shift not included), bands narrower than the "
            f"markers; z = (KMC - exact)/sigma_seeds: (a) {zc.size} points, rms "
            f"{math.sqrt(np.mean(zc ** 2)):.2f}, max |z| {np.max(np.abs(zc)):.2f}; (b) per bin on the "
            f"unshifted P_N (bins correlated through the normalisation, so these are a guide only; the "
            f"full-covariance T^2 is L29): "
            + "; ".join(f"N = {N}: {z.size} bins, rms {math.sqrt(np.mean(z ** 2)):.2f}, max |z| "
                        f"{np.max(np.abs(z)):.2f}" for N, z in fz.items())
            + f"; tests L12 (T^2 per n1) and L29 (T^2 over the seeds, full covariance) in "
            f"test_report_largeN.md; this is why the same functions are trusted for TL2 (and TL3); "
            f"data {os.path.basename(VL4_CSV)}")
    return [cap1, cap4]


def write_captions(caps):
    """Replace the lines of these figures in the captions file, keep the others."""
    keep = []
    names = {c.split(":", 1)[0] for c in caps}
    if os.path.exists(CAPTIONS):
        with open(CAPTIONS) as f:
            keep = [l.rstrip("\n") for l in f if l.split(":", 1)[0] not in names and l.strip()]
    with open(CAPTIONS, "w", newline="\n") as f:
        f.write("\n".join(keep + caps) + "\n")


def main(argv):
    L.NO_RUN = True
    data1 = tl1_data()
    d2 = tl2_data()
    rows = l15_rms(d2)
    d4, v1, v4 = tl4_data(), vl1_data(), vl4_data()
    if "--captions" not in argv:
        write_tl1_csv(data1)
        write_tl2_csv(d2)
        write_tl4_csv(d4)
        write_vl1_csv(v1)
        write_vl4_csv(v4)
        for p in (fig_tl1(data1), fig_yy1_check(data1), *fig_tl2(d2), fig_yy2_check(d2, rows),
                  fig_tl4(d4), fig_efgml4_check(d4), fig_vl1(v1), fig_vl4(v4)):
            print("written", os.path.relpath(p, L.HERE))
    write_captions(tl1_captions(data1, tl1_data("L23")) + tl2_captions(d2, rows) + tl4_captions(d4)
                   + vl_captions(v1, v4))
    print("written", os.path.relpath(CAPTIONS, L.HERE))


if __name__ == "__main__":
    main(sys.argv[1:])
