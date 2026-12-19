"""Figures of stage 20 (PHYSEXT_2SPECIES.md F) -> figures/PX*.png (300 dpi) and data/fig_summary_physext.txt.
Captions are written from the data. Light bands (+-2 sigma) instead of error bars; no text inside the plot areas.
  py -3.12 fig_physext.py
"""
import os

for _v in ("OMP_NUM_THREADS", "MKL_NUM_THREADS", "OPENBLAS_NUM_THREADS"):
    os.environ[_v] = "1"

import math
import shutil
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

sys.dont_write_bytecode = True
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import physext as P          # noqa: E402

FIG = os.path.join(P.HERE, "figures")
COLLECT = os.path.join(P.ROOT, "..", "figures", os.path.basename(P.HERE))
summary = []


def save(fig, name, caption):
    fig.tight_layout()
    os.makedirs(FIG, exist_ok=True)
    fig.savefig(os.path.join(FIG, name), dpi=300)
    plt.close(fig)
    os.makedirs(COLLECT, exist_ok=True)
    shutil.copy2(os.path.join(FIG, name), os.path.join(COLLECT, name))
    summary.append(f"{name}: {caption}")


def col(rows, key):
    return np.array([float(r[key]) for r in rows])


def band(ax, x, y, e, **kw):
    line, = ax.plot(x, y, **kw)
    ax.fill_between(x, y - 2 * e, y + 2 * e, alpha=0.25, color=line.get_color(), lw=0)
    return line


def onset_band(ax):
    ax.axvspan(6.22, 8.10, color="0.85", lw=0, zorder=0, label="KMC onset τ_c/N, N = 400–50 [EXD]")


# ================================================================================================ PX1 (P1)
def px1():
    rows = P.table("P1_fourier_existing.csv")
    bfr = P.table("P1_fourier_bf.csv")
    fig, (a, b, c) = plt.subplots(1, 3, figsize=(14, 4))
    for fam, db, ls in (("Q1", 0.1, "o-"), ("Q1", 0.05, "s-"), ("IP1", 0.1, "^--"), ("IP1", 0.05, "v--")):
        r = sorted([x for x in rows if x["fam"] == fam and float(x["dbeta"]) == db], key=lambda x: float(x["tau"]))
        lab = f"{'anti-phase' if fam == 'Q1' else 'in-phase (control)'}, Δβ = {db}"
        band(a, col(r, "tau_over_N"), col(r, "R"), col(r, "R_err"), marker=ls[0], ls=ls[1:], ms=4, label=lab)
        band(b, col(r, "tau_over_N"), np.abs(col(r, "corr")), col(r, "corr_err"), marker=ls[0], ls=ls[1:], ms=4, label=lab)
    for ax in (a, b):
        onset_band(ax)
        ax.set_xscale("log")
        ax.set_xlabel("drive period τ/N")
    a.axhline(1.0, color="k", lw=0.6)
    a.set(yscale="log", ylabel="harmonic power ratio R = (|c₁|² − floor)/(|c₂|² − floor)")
    b.set(ylabel="|corr(a_k, Q_dyn,k)| (per period)")
    a.legend(fontsize=7)
    for fam, db, N_list, mk in (("Q2", 0.05, (50, 200), "s"), ("Q1", 0.05, (100,), "s"), ("Q1", 0.1, (100,), "o")):
        for N in N_list:
            r = sorted([x for x in rows if x["fam"] == fam and float(x["dbeta"]) == db and int(x["N"]) == N
                        and math.isfinite(float(x["ell"]))], key=lambda x: float(x["tau"]))
            r = [x for x in r if 4.5 <= float(x["tau_over_N"]) <= 20]
            if r:
                c.plot(col(r, "tau_over_N"), col(r, "ell"), marker=mk, ls="-", ms=4, label=f"{fam} N = {N}, Δβ = {db}")
    for N in P.BF_N:
        r = sorted([x for x in bfr if int(x["N"]) == N and math.isfinite(float(x["ell"]))], key=lambda x: float(x["tau"]))
        if r:
            c.plot(col(r, "tau_over_N"), col(r, "ell"), marker="D", ls=":", ms=4, label=f"BF N = {N}, Δβ = 0.1")
    c.set(xscale="log", yscale="log", xlabel="drive period τ/N", ylabel="sign lifetime ℓ of a_k (periods)")
    c.legend(fontsize=6)
    q = [x for x in rows if x["fam"] == "Q1" and float(x["dbeta"]) == 0.1]
    below = [x for x in q if float(x["tau_over_N"]) < 7.26]
    ipc = max(abs(float(x["corr"])) for x in rows if x["fam"] == "IP1")
    save(fig, "PX1_period_doubling.png",
         "P1, N = 100 (stage-16 Q1/IP1, 3 seeds; Q2 N = 50/200 at Δβ 0.05; BF h = 0 one seed), 20 samples per period of "
         "n_tot = n1 + n2. (a) R = first- over second-harmonic power (white floor j = 7–9 removed): "
         f"{float(q[0]['R']):.1f}–{max(float(x['R']) for x in q):.1f} below onset, {float(q[-1]['R']):.2f} at τ/N = "
         f"{float(q[-1]['tau_over_N']):g} (Δβ 0.1). (b) correlation of the projected first harmonic a_k with Q_dyn,k: "
         f"{min(float(x['corr']) for x in below):.2f}–{max(float(x['corr']) for x in below):.2f} below onset (Δβ 0.1), "
         f"up to {max(float(x['corr']) for x in q):.2f} above; in-phase control ≤ {ipc:.2f}. (c) e-folding lifetime of "
         "sgn a_k. Grey band: KMC onset range τ_c/N = 6.2–8.1. Bands ±2σ (jackknife, seed × 10 blocks).")


# ================================================================================================ PX2 (P2)
def px2():
    rows = P.table("P2_bias_response.csv")
    if not rows:
        return
    fig, (a, b) = plt.subplots(1, 2, figsize=(11, 4))
    for N in P.BF_N:
        r = sorted([x for x in rows if int(x["N"]) == N], key=lambda x: float(x["tau"]))
        x = col(r, "tau_over_N")
        l = band(a, x, col(r, "chi_h0.0025"), col(r, "chi_h0.0025_err"), marker="o", ms=4, label=f"χ_h (h = 0.0025), N = {N}")
        a.plot(x, col(r, "chi_h0.005"), marker="s", ms=3, ls=":", color=l.get_color(), label=f"χ_h (h = 0.005), N = {N}")
        band(b, x, col(r, "chi_full"), col(r, "chi_full_err"), marker="o", ms=4, color=l.get_color(), label=f"N⟨Q²⟩, N = {N}")
        b.plot(x, col(r, "chi"), marker="^", ms=3, ls="--", color=l.get_color(), label=f"N(⟨Q²⟩ − ⟨|Q|⟩²), N = {N}")
    for ax in (a, b):
        onset_band(ax)
        ax.set(xscale="log", yscale="log", xlabel="drive period τ/N")
    a.set_ylabel("bias response χ_h = −⟨Q_dyn⟩/h (1/rate)")
    b.set_ylabel("fluctuation N var(Q_dyn) at h = 0")
    a.legend(fontsize=6)
    b.legend(fontsize=6)
    mx = {N: max((float(x["chi_h0.0025"]), float(x["tau_over_N"])) for x in rows if int(x["N"]) == N) for N in P.BF_N}
    save(fig, "PX2_bias_response.png",
         "P2 family BF: square wave Δβ = 0.1 plus static bias h (β1 = β0 − Δβ s + h, β2 = β0 + Δβ s − h), 3 seeds, "
         "run length max(2000 τ, 2×10⁴ N); Q_dyn per period from one block per period, or (memory cap, spec G(12): N = 100 τ/N 0.5, N = 200 τ/N ≤ 2.9, all N = 400) the 20-sample Riemann mean. (a) χ_h = −⟨Q_dyn⟩(h)/h; maximum "
         + ", ".join(f"{v[0]:.3g} at τ/N {v[1]:g} (N {N})" for N, v in mx.items())
         + ". (b) N⟨Q²⟩ (full variance, ⟨Q⟩ = 0) and the [PB] χ_dyn = N(⟨Q²⟩ − ⟨|Q|⟩²). Grey band: onset range. "
         "Bands ±2σ (larger of jackknife block and seed errors).")


# ================================================================================================ PX3 (P3)
def px3():
    d, s = P.ld_tables()
    ld = P.ld_analysis()
    fig, (a, b) = plt.subplots(1, 2, figsize=(11, 4))
    keys = sorted({r["tau_over_N"] for r in s if r["N"] == "8" and r["current"] == "Jm"}, key=lambda k: float(k or 0))
    tf = {(t["N"], str(t["tau_over_N"])): t for t in ld["tele"]}
    for key, lab in (("0.1", "fast, τ/N = 0.1"), ("7.507", "near onset, τ/N = τ*/N = 7.51"), ("50.0", "slow, τ/N = 50")):
        pts = sorted((float(r["s"]), float(r["lambda"])) for r in s if r["N"] == "8" and r["current"] == "Jm"
                     and r["tau_over_N"] == key)
        ss, ll = np.array([p[0] for p in pts]), np.array([p[1] for p in pts])
        l, = a.plot(ss, ll, "o", ms=3, label=f"exact N = 8, {lab}")
        t = tf[(8, key)]
        sf = np.linspace(-1, 1, 201)
        a.plot(sf, P.telegraph(sf, t["r_free"], t["dJ_free"]), "-", color=l.get_color(), lw=0.8,
               label=f"telegraph fit (|s| ≤ 1), r = {t['r_free']:.3f}")
    a.set(xlabel="counting field s", ylabel="SCGF λ₋(s) of J₁ − J₂ (1/time)")
    a.legend(fontsize=6)
    for N in (4, 6, 8):
        st, x, y = ld["curv"][N]
        l, = b.plot(x, y / N, "o-", ms=4, label=f"N = {N}")
        b.axhline(st / N, color=l.get_color(), ls=":", lw=0.8)
    b.axvspan(7.41, 7.88, color="0.85", lw=0, zorder=0, label="exact τ*/N, N = 6–10 [XN]")
    b.set(xscale="log", xlabel="drive period τ/N", ylabel="curvature λ₋''(0)/N")
    b.legend(fontsize=7)
    st = [ld["curv"][N][0] for N in (4, 6, 8)]
    save(fig, "PX3_current_large_deviations.png",
         "P3 exact tilted Floquet SCGF of J₋ = J₁ − J₂ (β0 = 0.275, Δβ = 0.1). (a) λ₋(s) at N = 8 for fast, near-onset and slow "
         "drive with two-parameter telegraph fits λ = −r + sqrt(r² + (sΔJ/2)²) on |s| ≤ 1. (b) λ₋''(0)/N against τ/N "
         f"(dotted: static values; static λ₋''(0) = {st[0]:.3f}, {st[1]:.3f}, {st[2]:.3f} for N = 4, 6, 8); log-midpoint "
         "crossover τ/N = " + ", ".join(f"{ld['cross'][N]:.1f}" for N in (4, 6, 8)) + "; grey band: exact τ*/N.")


# ================================================================================================ PX4 (P4)
def px4():
    mf = P.table("MF_ramp.csv")
    hs = P.mf_hs()
    rp = P.table("P4_ramp_kmc.csv")
    fig, (a, b) = plt.subplots(1, 2, figsize=(11, 4))
    for kind, ls in (("cont", "-"), ("stair", "--")):
        r = sorted([x for x in mf if x["kind"] == kind and math.isfinite(float(x["h_sw"]))], key=lambda x: float(x["r"]))
        hv = col(r, "h_sw")
        a.plot(col(r, "r"), hv - hs, ls, label=f"MF N = 100, {'continuous ramp' if kind == 'cont' else 'staircase M = 200'}")
        b.plot(col(r, "r"), hv, ls, label=f"MF N = 100, {'continuous' if kind == 'cont' else 'staircase'}")
    for N in sorted({int(x["N"]) for x in rp}):
        r = sorted([x for x in rp if int(x["N"]) == N and math.isfinite(float(x["h_sw"]))], key=lambda x: float(x["r"]))
        if not r:
            continue
        h, e = col(r, "h_sw"), col(r, "h_sw_err")
        pos = h - hs > 0
        a.plot(col(r, "r")[pos], (h - hs)[pos], "o", ms=4, label=f"KMC N = {N}")
        band(b, col(r, "r"), h, e, marker="o", ms=4, label=f"KMC N = {N}")
    rr = np.geomspace(1.3e-6, 1e-4, 10)
    a.plot(rr, 0.009 * (rr / 1.3e-6) ** (2 / 3), "k:", lw=0.8, label="slope 2/3 (saddle node)")
    a.plot(rr, 0.009 * (rr / 1.3e-6) ** 0.5, "k-.", lw=0.8, label="slope 1/2")
    b.axhline(hs, color="k", lw=0.6)
    a.set(xscale="log", yscale="log", xlabel="ramp rate r = 4Δβ/τ (1/time²)", ylabel="lag h_sw − h_s (rate units)")
    b.set(xscale="log", xlabel="ramp rate r = 4Δβ/τ (1/time²)", ylabel="switching field h_sw (rate units)")
    a.legend(fontsize=6)
    b.legend(fontsize=6)
    cont = [x for x in mf if x["kind"] == "cont"]
    save(fig, "PX4_ramp_lag.png",
         f"P4 triangle ramp of amplitude Δβ = 0.1 (β1 = β0 − g, β2 = β0 + g); h_sw = ramp value at the zero of m. MF static "
         f"spinodal h_s(N = 100) = {hs:.5f} (horizontal line in b). (a) lag against ramp rate, log–log, with 2/3 and 1/2 guides "
         f"(all KMC h_sw lie above h_s: min {min(float(x['h_sw']) for x in rp if math.isfinite(float(x['h_sw']))):.4f}). (b) h_sw itself; KMC triangle staircase M = 200, 200 periods, "
         "3 seeds (N = 100, 200), 2 seeds (N = 400); bands ±2σ (sem over switched halves). MF orbits switch only for τ/N ≥ "
         f"{min(float(x['tau_over_N']) for x in cont if math.isfinite(float(x['h_sw']))):.1f}.")


# ================================================================================================ PX5, PX6 (appendix)
def px5():
    pc = P.p4c()
    fig, ax = plt.subplots(figsize=(6, 4))
    for name, mk in (("square_SP1", "o"), ("sine_SP3", "s")):
        v = pc[name]
        w, d, A, e = (np.array(z) for z in zip(*v["points"]))
        x = w ** v["a"] * d ** v["b"]
        ax.plot(x, A, mk, ms=4, label=f"{'square SP1' if 'SP1' in name else 'sine SP3'}: a = {v['a']:.2f}, b = {v['b']:.2f}")
    ax.set(xscale="log", yscale="log", xlabel="scaling variable ω^a Δβ^b", ylabel="one-lobe loop area A (particles × particles)")
    ax.legend(fontsize=7)
    save(fig, "PX5_area_collapse.png",
         "P4c: stage-15 one-lobe areas (N = 100, 4 seeds; points with A > 3σ) against ω^a Δβ^b with the fitted exponents: "
         + "; ".join(f"{k}: a = {v['a']:.2f} ± {v['a_err']:.2f}, b = {v['b']:.2f} ± {v['b_err']:.2f}, χ²/dof = {v['chi2dof']:.0f}"
                     for k, v in pc.items()) + " (large χ²/dof: a single power law does not describe the data).")


def px6():
    k5 = P.table("P5_kur_kmc.csv")
    d, _ = P.ld_tables()
    fig, ax = plt.subplots(figsize=(6.5, 4))
    for fam, N in (("DR1", 200), ("DR3", 50), ("DR3", 400)):
        r = sorted([x for x in k5 if x["family"] == fam and int(x["N"]) == N], key=lambda x: float(x["tau"]))
        x = col(r, "tau_over_N")
        band(ax, x, col(r, "margin1"), col(r, "margin1_err"), marker="o", ms=2, lw=0.6, label=f"KMC J₁, {fam} N = {N}")
        band(ax, x, col(r, "margin_tot"), col(r, "margin_tot_err"), marker="s", ms=2, lw=0.6, label=f"KMC J_tot, {fam} N = {N}")
    for N in (4, 6, 8):
        for cur, ls in (("J1", "-"), ("Jtot", "--")):
            r = sorted([x for x in d if int(x["N"]) == N and x["current"] == cur and x["tau"] != ""],
                       key=lambda x: float(x["tau"]))
            aa = {x["tau"]: float(x["a"]) for x in d if int(x["N"]) == N and x["current"] == "J1" and x["tau"] != ""}
            y = [float(x["F"]) * aa[x["tau"]] / float(x["d1"]) for x in r]
            ax.plot(col(r, "tau_over_N"), y, ls, color="k", lw=0.6 + 0.3 * (N - 4) / 2,
                    label=f"exact N = {N}, {cur}" if N == 8 or cur == "J1" else None)
    ax.axhline(1, color="r", lw=0.8, label="KUR bound F a/J = 1")
    ax.set(xscale="log", yscale="log", xlabel="drive period τ/N", ylabel="KUR margin F a / J")
    ax.legend(fontsize=5, ncol=2)
    save(fig, "PX6_kur_margin.png",
         "P5 kinetic uncertainty relation F ≥ J/a (a = total jump rate). KMC: stage-9 runs (stage-17 E37 Fano factors), "
         f"a = events/t_final; minimum margin {min(float(x['margin1']) for x in k5):.0f} (J₁) and "
         f"{min(float(x['margin_tot']) for x in k5):.1f} (J_tot) over {len(k5)} points. Exact: N = 4, 6, 8 tilted Floquet "
         "SCGF (thin to thick). Bands ±2σ.")


if __name__ == "__main__":
    for f in (px1, px2, px3, px4, px5, px6):
        try:
            f()
        except Exception as ex:                                      # report and continue (one figure at a time)
            print(f"{f.__name__}: {type(ex).__name__}: {ex}")
    with open(os.path.join(P.DATA, "fig_summary_physext.txt"), "w", encoding="utf-8", newline="\n") as fo:
        fo.write("\n\n".join(summary) + "\n")
    print(f"{len(summary)} figures written")
