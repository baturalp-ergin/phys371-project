"""fig_sdamp.py - stage 15 figures FA1 (speed vs dbeta) and FA2 (x-hat(t) examples). Run: py -3.12 fig_sdamp.py"""
import os
for _v in ("OMP_NUM_THREADS", "MKL_NUM_THREADS", "OPENBLAS_NUM_THREADS"):
    os.environ.setdefault(_v, "1")
import csv
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import sdamp as s

OUT = os.path.join(s.HERE, "figures")
rows = [r for r in csv.DictReader(l for l in open(os.path.join(s.HERE, "data", "AM1_speed_vs_dbeta.csv")) if not l.startswith("#"))]
main = [r for r in rows if (float(r["db"]), int(r["tau"])) in {(0.02, 30000), (0.03, 13300), (0.05, 8000), (0.075, 5300), (0.1, 4000), (0.15, 5400), (0.2, 2000), (0.25, 6400)}]
main.sort(key=lambda r: float(r["db"]))
d = np.array([float(r["db"]) for r in main]); v = np.array([float(r["speed"]) for r in main]); e = np.array([float(r["err"]) for r in main])
vd = np.array([float(r["V_dwt"]) for r in main])
tau = {float(r["db"]): int(r["tau"]) for r in main}
rob = [(dd, s.point_robust(dd, tau[dd], 5 if dd <= 0.1 else 2)) for dd in d if dd >= 0.075]

fig, ax = plt.subplots(figsize=(5.2, 3.8))
ax.fill_between(d, v - e, v + e, color="C0", alpha=0.25, lw=0)
ax.plot(d, v, "o-", color="C0", ms=4, lw=1, label="stage-13 window fit")
ax.fill_between([a for a, _ in rob], [r["v_up"] - r["e_up"] for _, r in rob], [r["v_up"] + r["e_up"] for _, r in rob], color="C3", alpha=0.25, lw=0)
ax.plot([a for a, _ in rob], [r["v_up"] for _, r in rob], "s-", color="C3", ms=4, lw=1, label="jump-robust rising branch")
ax.plot(d, vd, "^--", color="C2", ms=4, lw=1, label=r"domain-wall $V$ from measured plateaus")
ax.plot([0.05, 0.1], [0.1321, 0.2833], "kx", ms=6, label="mean-field front")
ax.axhline(0.275, color="gray", ls=":", lw=1, label=r"$\rho_L\to0$ limit, $v=\beta_0$")
ax.set_xlabel(r"drive amplitude $\Delta\beta$"); ax.set_ylabel("shock speed $v$ (sites per time unit)")
ax.legend(fontsize=7, frameon=False); ax.set_xlim(0, 0.26); ax.set_ylim(0, 1.3)
fig.tight_layout(); fig.savefig(os.path.join(OUT, "FA1_speed_vs_dbeta.png"), dpi=300); plt.close(fig)

fig, axs = plt.subplots(1, 3, figsize=(9, 3.0), sharey=True)
for ax, (db, t, dt) in zip(axs, [(0.05, 8000, 5), (0.15, 5400, 2), (0.25, 6400, 2)]):
    o = s.cr.read_output(os.path.join(s.DATA, s.tag(db, t, 0) + ".csv"))
    _, arr = s.cr.config_array(o)
    K = t // dt
    _, x, _, _ = s.cr.locate(arr[5 * K:6 * K])
    ax.plot(dt * np.arange(K // 2), x[:K // 2], ".", ms=2, color="C0")
    ax.set_xlabel(r"time $t$ in the half-period"); ax.set_title(rf"$\Delta\beta={db}$, $\tau={t}$", fontsize=9)
axs[0].set_ylabel(r"fitted wall position $\hat x$ (site)")
fig.tight_layout(); fig.savefig(os.path.join(OUT, "FA2_wall_position_examples.png"), dpi=300); plt.close(fig)
print("rob", [(a, round(r["v_up"], 4), round(r["e_up"], 4)) for a, r in rob])
