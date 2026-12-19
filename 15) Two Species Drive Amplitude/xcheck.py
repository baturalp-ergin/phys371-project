"""xcheck.py - stage 15 cross-check of the shock speed WITHOUT the per-configuration step locator.
Phase-averaged species-1 density profile rho(x, t_phase) over all CP-folded half-periods and seeds; the
front = level crossing rho = LEVEL of the coarse-grained profile; speed = slope of its position."""
import os
for _v in ("OMP_NUM_THREADS", "MKL_NUM_THREADS", "OPENBLAS_NUM_THREADS"):
    os.environ.setdefault(_v, "1")
import sys
import numpy as np
import sdamp as s

def profile(db, tau, dt):
    K = tau // dt; h = K // 2
    acc = np.zeros((h, s.N)); cnt = 0
    per_seed = []
    for k in range(s.N_SEEDS):
        o = s.cr.read_output(os.path.join(s.DATA, s.tag(db, tau, k) + ".csv"))
        _, arr = s.cr.config_array(o)
        a = arr.reshape(-1, K, s.N)          # periods
        halves = np.concatenate([a[:, :h], a[:, h:]], axis=0)    # (2M, h, N)
        sp = np.zeros((h, s.N)); c = 0
        for H in halves:
            d = (H == 1).sum(1).astype(int) - (H == 2).sum(1)
            if d.mean() >= 0:
                sig = (H == 1)
            else:
                sig = (H[:, ::-1] == 2)
            sp += sig; c += 1
        per_seed.append(sp / c); acc += sp; cnt += c
    return acc / cnt, np.array(per_seed)

def front(prof, level, dt):
    """position of the first (from the left) up-crossing of level in the smoothed profile, per time row"""
    xs = []
    for row in prof:
        r = np.convolve(row, np.ones(9) / 9, mode="same")
        idx = np.where((r[:-1] < level) & (r[1:] >= level))[0]
        xs.append(idx[-1] + (level - r[idx[-1]]) / (r[idx[-1] + 1] - r[idx[-1]]) if idx.size else np.nan)   # last up-crossing
    return np.array(xs)

if __name__ == "__main__":
    db, tau, dt = float(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3])
    prof, ps = profile(db, tau, dt)
    for lev in (0.4, 0.5, 0.6):
        x = front(prof, lev, dt)
        t = dt * np.arange(x.size)
        print(lev, "x(t) every 1/16 of half:", [round(v, 1) for v in x[::max(1, x.size // 16)]])


def slope(prof, dt, level=0.5, lo=40, hi=160):
    x = front(prof, level, dt)
    t = dt * np.arange(x.size)
    # keep the stretch where the front is moving left through [lo, hi] (largest contiguous run)
    ok = np.isfinite(x) & (x >= lo) & (x <= hi)
    i = np.where(ok)[0]
    if i.size < 6:
        return np.nan
    return np.polyfit(t[i], x[i], 1)[0]

def run_all(points):
    out = []
    for db, tau, dt in points:
        prof, ps = profile(db, tau, dt)
        v = slope(prof, dt)
        vs = np.array([slope(p, dt) for p in ps])
        e = np.nanstd(vs, ddof=1) / np.sqrt(np.isfinite(vs).sum())
        v4 = slope(prof, dt, 0.4); v6 = slope(prof, dt, 0.6)
        out.append((db, tau, v, e, v4, v6))
        print(f"db={db:<6g} tau={tau:<6d} front slope (level 0.5) {v:+.4f} +- {e:.4f}  (levels 0.4 / 0.6: {v4:+.4f} / {v6:+.4f})", flush=True)
    return out
