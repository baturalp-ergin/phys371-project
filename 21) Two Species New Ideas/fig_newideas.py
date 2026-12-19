"""fig_newideas.py - stage 21 figures NX1-NX8 (NEWIDEAS_2SPECIES.md §F) from the data/*.csv summaries.

PNG 300 dpi into figures/; light error bands (no bars or caps), no text inside the plot area,
captions written from the data into data/fig_summary_newideas.txt. Usage: py -3.12 fig_newideas.py
"""
import os
for _v in ("OMP_NUM_THREADS", "MKL_NUM_THREADS", "OPENBLAS_NUM_THREADS"):
    os.environ[_v] = "1"
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import newideas as ni

FIG = ni.HERE / "figures"
C = ["#257de0", "#f47230", "#00b894", "#f2a600"]       # fixed categorical order (validated slots 1-4)
MK = ["o", "s", "^", "D"]                               # secondary encoding
GRAY = "#666666"
plt.rcParams.update({"font.size": 9, "axes.spines.top": False, "axes.spines.right": False,
                     "axes.grid": True, "grid.color": "#e6e6e6", "grid.linewidth": 0.6, "lines.linewidth": 2,
                     "legend.frameon": False, "savefig.dpi": 300})
CAPTIONS = []


def band(ax, x, y, e, k, label, ls="-"):
    x, y, e = map(np.asarray, (x, y, e))
    ax.fill_between(x, y - e, y + e, color=C[k], alpha=0.18, lw=0)
    ax.plot(x, y, ls, color=C[k], marker=MK[k], ms=4, label=label)


def rows_of(name):
    p = ni.DATA / name
    return ni.read_csv(p) if p.exists() else []


def save(fig, name, caption):
    FIG.mkdir(exist_ok=True)
    fig.tight_layout()
    fig.savefig(FIG / f"{name}.png")
    plt.close(fig)
    CAPTIONS.append(f"{name}: {caption}")


def nx1():
    tg = rows_of("TG_summary.csv"); mf = rows_of("MF_telegraph.csv"); q1 = ni.q1_control()
    if not tg:
        return
    fig, (a, b) = plt.subplots(1, 2, figsize=(7.2, 3.0))
    for k, db in enumerate(ni.TG_DB):
        r = [x for x in tg if x["dbeta"] == db]
        x = [q["tau_over_N"] for q in r]
        band(a, x, [q["Pf"] for q in r], [q["Pf_err"] for q in r], k, f"KMC telegraph, Δβ = {db:g}")
        ren = np.array([q["Pf_renewal"] for q in r]); ere = np.array([q["Pf_renewal_err"] for q in r])
        a.fill_between(x, ren - ere, ren + ere, color=C[k], alpha=0.10, lw=0)
        a.plot(x, ren, "--", color=C[k], lw=1.2, label=f"renewal from square wave, Δβ = {db:g}")
        m = [q for q in mf if q["dbeta"] == db]
        if m:
            a.plot([q["tau_over_N"] for q in m], [q["Pf_mf"] for q in m], ":", color=C[k], lw=1.2, label=f"MF telegraph, Δβ = {db:g}")
        band(b, x, [q["Qd"] for q in r], [q["Qd_err"] for q in r], k, f"telegraph, Δβ = {db:g}")
        s = sorted([q for q in q1 if abs(q["dbeta"] - db) < 1e-9], key=lambda q: q["tau"])
        if s:
            b.plot([q["tau_over_N"] for q in s], [q["absQ"] for q in s], "--", color=C[k], lw=1.2, label=f"square wave, Δβ = {db:g}")
    for ax in (a, b):
        ax.set_xscale("log"); ax.set_xlabel("τ/N (mean drive period / lattice size)")
    a.set_ylabel("follow fraction P_f"); b.set_ylabel("⟨|n₁ − n₂|⟩/N")
    a.legend(fontsize=6, loc="lower right"); b.legend(fontsize=6)
    pf = {db: [x for x in tg if x["dbeta"] == db] for db in ni.TG_DB}
    cap = ("Telegraph (Poisson-switched) drive vs square wave, N = 100, β₀ = 0.275, 3 seeds. Left: probability that a dwell ends "
           "with the sign of n₁ − n₂ favoured by that dwell, KMC (bands = 1σ), renewal prediction from the square-wave switching "
           "probabilities of stage 16 (dashed), MF piecewise-deterministic model (dotted). Right: dwell-averaged order parameter, "
           "telegraph vs square wave (stage 16 Q1). " +
           "; ".join(f"Δβ = {db:g}: P_f from {min(q['Pf'] for q in v):.2f} to {max(q['Pf'] for q in v):.2f}" for db, v in pf.items() if v) + ".")
    save(fig, "NX1_telegraph", cap)


def nx2():
    sc = rows_of("SC_summary.csv")
    if not sc:
        return
    fig, (a, b) = plt.subplots(1, 2, figsize=(7.2, 3.0))
    for k, db in enumerate(ni.SC_DB):
        r = sorted([x for x in sc if x["dbeta"] == db], key=lambda q: q["N"])
        n = [q["N"] for q in r]
        band(a, n, [q["v2c"] for q in r], [q["v2c_err"] for q in r], k, f"second-class speed, Δβ = {db:g}")
        if "v_dw" in r[0]:
            a.plot(n, [q["v_dw"] for q in r], "--", color=C[k], lw=1.2, label=f"ρ₊ + ρ₋ − 1, Δβ = {db:g}")
        band(b, n, [q["D"] for q in r], [q["D_err"] for q in r], k, f"measured D, Δβ = {db:g}")
        if "D_dw" in r[0]:
            b.plot(n, [q["D_dw"] for q in r], "--", color=C[k], lw=1.2, label=f"domain-wall theory, Δβ = {db:g}")
    a.axhspan(0.23, 0.25, color=GRAY, alpha=0.12, lw=0, label="stage 18 profile estimators (Δβ = 0.1)")
    a.axhline(0.29, color=GRAY, lw=1, ls="-.", label="stage 18 window fit (Δβ = 0.1)")
    for ax in (a, b):
        ax.set_xscale("log"); ax.set_xlabel("N (sites)")
    a.set_ylabel("shock speed (sites per unit time)"); b.set_ylabel("shock diffusion D (sites² per unit time)")
    a.legend(fontsize=6); b.legend(fontsize=6)
    cap = ("Species-1 shock tracked by one second-class particle, square wave, τ = 25N, β₀ = 0.275, 6 seeds × 200 periods. "
           "Left: speed 0.4N/⟨first-passage time from 0.6N to 0.2N⟩ (fast part of the crossing; the tracker first drifts slowly near the right end while the old species-2 domain dissolves) vs the domain-wall value ρ₊ + ρ₋ − 1 and the stage-18 "
           "estimators. Right: D = Var(Δt)v³/(0.8N) (drifted random walk) vs domain-wall theory with measured plateau densities. " +
           "; ".join(f"Δβ = {q['dbeta']:g}, N = {q['N']:.0f}: v = {q['v2c']:.3f} ± {q['v2c_err']:.3f}" for q in sc) + ".")
    save(fig, "NX2_second_class", cap)


def onset_rows(fam):
    out = []
    p = ni.DATA / "onsets_newideas.txt"
    if p.exists():
        for line in open(p, encoding="utf-8"):
            if line.startswith(fam + " "):
                key = float(line.split()[1].rstrip(":"))
                x0 = line.split("x_half = ")[1].split(";")[0].split(" +- ")
                try:
                    out.append((key, float(x0[0]), float(x0[1])))
                except ValueError:
                    pass
    return out


def nx3():
    mf = rows_of("MF_onsets.csv")
    fig, (a, b) = plt.subplots(1, 2, figsize=(7.2, 3.0))
    sq = onset_rows("SP1")[0] if onset_rows("SP1") else (1.0, np.nan, np.nan)   # r = delta = 1: SP1, same estimator
    for ax, fam, key, xl in ((a, "SB", "r", "slow-bond rate factor r"), (b, "DL", "delta", "swap rate δ")):
        o = sorted(onset_rows(fam) + [sq])
        if o:
            band(ax, [q[0] for q in o], [q[1] for q in o], [q[2] for q in o], 0, "KMC onset (one-lobe area rule)")
        m = sorted([(q[key], q["mf_onset"]) for q in mf if np.isfinite(q["mf_onset"]) and
                    ((fam == "SB" and q["delta"] == 1 and q["case"] == "sym") or (fam == "DL" and q["r"] == 1 and q["case"] == "sym"))])
        if m:
            ax.plot([q[0] for q in m], [q[1] for q in m], "--", color=C[1], marker=MK[1], ms=4, label="mean field")
        ax.set_xlabel(xl); ax.set_ylabel("hysteresis onset τ_c/N")
        ax.legend(fontsize=6)
    b.set_xscale("log")
    cap = ("Hysteresis onset τ_c/N (τ/N where the one-lobe area first reaches half its saturated value, 15-point grid) for a slow "
           "bond in the middle (left) and for the swap rate δ (right); square wave Δβ = 0.1, N = 100, 3 seeds; the point r = δ = 1 is "
           "stage 15 SP1 with the same estimator and grid. "
           "MF = first locked→following change of the mean-field orbit. Values: " +
           "; ".join(f"{f} {k:g}: {x:.2f} ± {e:.2f}" for f in ("SB", "DL") for k, x, e in onset_rows(f)) + ".")
    save(fig, "NX3_onsets", cap)


def nx4():
    os_ = rows_of("OS_summary.csv")
    if not os_:
        return
    sp1 = ni.read_csv(ni.CODE / "15) Two Species Drive Amplitude" / "data" / "SP1_summary.csv")
    fig, (a, b) = plt.subplots(1, 2, figsize=(7.2, 3.0))
    for k, db in enumerate(ni.OS_DB):
        r = sorted([x for x in os_ if x["dbeta"] == db], key=lambda q: q["tau"])
        x = [q["tau_over_N"] for q in r]
        band(a, x, [q["spread"] / ni.N_QUICK for q in r], [q["spread_err"] / ni.N_QUICK for q in r], k, f"β₁ only, Δβ = {db:g}")
        band(b, x, [q["A"] / ni.N_QUICK ** 2 for q in r], [q["A_err"] / ni.N_QUICK ** 2 for q in r], k, f"β₁ only, Δβ = {db:g}")
    s = sorted([q for q in sp1 if abs(q["dbeta"] - 0.1) < 1e-9], key=lambda q: q["tau"])
    a.plot([q["tau_over_N"] for q in s], [q["spread"] / ni.N_QUICK for q in s], "--", color=C[2], lw=1.2, label="both exits, Δβ = 0.1 (SP1)")
    b.plot([q["tau_over_N"] for q in s], [q["A"] / ni.N_QUICK ** 2 for q in s], "--", color=C[2], lw=1.2, label="both exits, Δβ = 0.1 (SP1)")
    for ax in (a, b):
        ax.set_xscale("log"); ax.set_xlabel("τ/N")
        ax.legend(fontsize=6)
    a.set_ylabel("spread Δ̄/N"); b.set_ylabel("one-lobe area A/N²")
    eps = {db: max(abs(q["eps_mean"]) for q in os_ if q["dbeta"] == db) / ni.N_QUICK for db in ni.OS_DB}
    cap = ("Driving only the species-1 exit (β₁ = β₀ ∓ Δβ, β₂ = β₀ = 0.275) vs the symmetric drive (stage 15 SP1), N = 100, 3 seeds. "
           "Left: spread; right: one-lobe hysteresis area. Largest |period mean of n₁ − n₂|/N: " +
           ", ".join(f"{v:.3f} (Δβ = {db:g})" for db, v in eps.items()) + ".")
    save(fig, "NX4_one_species_drive", cap)


def nx5_to_nx8():
    l5 = rows_of("N5_letters.csv")
    if l5:
        fig, a = plt.subplots(figsize=(3.6, 3.0))
        for k, kind in enumerate(("max", "min")):
            r = [q for q in l5 if q["kind"] == kind]
            a.plot([q["dbeta"] for q in r], [q["tau_over_N"] for q in r], MK[k], color=C[k], ls="none", label=f"spread {kind}, τ/N")
            a.plot([q["dbeta"] for q in r], [q["x_v"] for q in r], MK[k], color=C[k], mfc="none", ls="none", label=f"spread {kind}, τv/N")
        a.set_xlabel("drive amplitude Δβ"); a.set_ylabel("extremum position"); a.set_yscale("log"); a.legend(fontsize=6)
        head = open(ni.DATA / "N5_letters.csv", encoding="utf-8").readline().strip()
        save(fig, "NX5_letter_scaling", "Positions of the spread extrema (letters) of stage 15 SP1 (N = 100) in τ/N (filled) and in τv(Δβ)/N "
             f"(open, v = 3.9Δβ^1.13). {head.split('; ', 1)[1]}.")
    sb = rows_of("SBS_profiles.csv")
    if sb:
        fig, a = plt.subplots(figsize=(3.6, 3.0))
        for k, r in enumerate(sorted({q["r"] for q in sb}, reverse=True)):
            p = [q for q in sb if q["r"] == r]
            a.plot([q["i"] for q in p], [q["rho1"] + q["rho2"] for q in p], color=C[k], label=f"r = {r:g}")
        a.set_xlabel("site i"); a.set_ylabel("total density ρ₁ + ρ₂"); a.legend(fontsize=6)
        save(fig, "NX6_slow_bond_profiles", "Static total density profile with a slow bond at bond 50, N = 100, β₁ = β₂ = 0.275, 3 seeds × 5×10⁶. "
             + ", ".join(f"r = {r:g}: J₁ = {next(q['J1'] for q in sb if q['r'] == r):.4f}" for r in sorted({q['r'] for q in sb})) + ".")
    tk = rows_of("DLS_tauK.csv")
    if tk:
        fig, a = plt.subplots(figsize=(3.6, 3.0))
        band(a, [q["delta"] for q in tk], [q["tau_K"] for q in tk], [q["tau_K_err"] for q in tk], 0, "KMC, N = 100")
        a.set_xscale("log"); a.set_yscale("log"); a.set_xlabel("swap rate δ"); a.set_ylabel("static flip time τ_K (time units)")
        a.legend(fontsize=6)
        save(fig, "NX7_flip_time_delta", "Static flip time of the symmetry-broken state vs swap rate, N = 100, β = 0.275, 3 seeds × 10⁷: "
             + ", ".join(f"δ = {q['delta']:g}: {q['tau_K']:.3g} ± {q['tau_K_err']:.2g}" for q in tk) + ".")


if __name__ == "__main__":
    for f in (nx1, nx2, nx3, nx4, nx5_to_nx8):
        try:
            f()
        except Exception as e:                       # one broken panel must not stop the others
            CAPTIONS.append(f"{f.__name__}: NOT DRAWN ({type(e).__name__}: {e})")
    with open(ni.DATA / "fig_summary_newideas.txt", "w", encoding="utf-8") as fh:
        fh.write("\n\n".join(CAPTIONS) + "\n")
    print(f"{len(CAPTIONS)} figures/captions")
