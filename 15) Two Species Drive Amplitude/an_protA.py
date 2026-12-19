"""an_protA.py - stage 15 part 2, STOP 2 analysis: boundary tau_c/N of the order parameter Q (E34, E9) from the
SP1/SP2 summaries and its comparison with the MF window. Run: py -3.12 an_protA.py"""
import os
for _v in ("OMP_NUM_THREADS", "MKL_NUM_THREADS", "OPENBLAS_NUM_THREADS"):
    os.environ.setdefault(_v, "1")
import csv
import numpy as np
import protA as P

def read_sum(fam):
    return [{k: float(v) for k, v in r.items()} for r in csv.DictReader(l for l in open(os.path.join(P.DATA, fam + "_summary.csv")) if not l.startswith("#"))]

def boundary(rows, key=None):
    """Two crossover measures from tau/N (sorted):
    (a) onset x0 = zero of the straight-line fit of |A| (one-lobe area) against tau/N over the points with 0.2 A_sat <= A <= 0.8 A_sat
        (A_sat = mean of the two largest-tau points; weights 1/A_err) -- the stage-9 D29 type of onset, window chosen here;
    (b) half-order tau_1/2/N: first crossing of Q below.. above 0.5 Q(tau_max) (linear in log tau).
    Returns dict (x0, x0_err, n_fit, half, A_sat, Q_max); None where undefined (A_sat < 20 = no hysteresis loop in the grid)."""
    rows = sorted(rows, key=lambda r: r["tau"])
    x = np.array([r["tau_over_N"] for r in rows]); A = np.array([r["A"] for r in rows]); eA = np.array([r["A_err"] for r in rows])
    Q = np.array([r["Q"] for r in rows]); tau = np.array([r["tau"] for r in rows])
    ok = np.isfinite(A)
    Asat = float(np.mean(A[ok][-2:])) if ok.sum() >= 2 else np.nan
    out = {"x0": None, "x0_err": None, "n_fit": 0, "half": None, "A_sat": Asat, "Q_max": float(Q[-1])}
    if np.isfinite(Asat) and Asat >= 20:
        sel = ok & (A >= 0.2 * Asat) & (A <= 0.8 * Asat)
        if sel.sum() >= 3:
            w = 1.0 / np.maximum(eA[sel], 1e-6)
            c, cov = np.polyfit(x[sel], A[sel], 1, w=w, cov="unscaled")
            x0 = -c[1] / c[0]
            g = np.array([c[1] / c[0] ** 2, -1 / c[0]])
            out.update(x0=float(x0), x0_err=float(np.sqrt(g @ cov @ g)), n_fit=int(sel.sum()))
    h = 0.5 * Q[-1]
    above = np.where(Q >= h)[0]
    if Q[-1] > 0.1 and above.size and above[0] > 0:
        i = above[0]
        xc = np.log(tau[i - 1]) + (h - Q[i - 1]) / (Q[i] - Q[i - 1]) * (np.log(tau[i]) - np.log(tau[i - 1]))
        out["half"] = float(np.exp(xc) / P.N)
    return out


def mf_window(b0, db):
    cl = P.mf_classes(b0, db)
    ts = sorted(cl)
    lock = [t for t in ts if cl[t] == "locked"]
    foll = [t for t in ts if cl[t] == "following"]
    lo = max([t for t in lock if all(cl[u] == "locked" for u in ts if u <= t)], default=None)
    hi = min([t for t in foll if t > (lo or 0)], default=None)
    return (lo / P.N if lo else None, hi / P.N if hi else None)

if __name__ == "__main__":
    out = []
    for fam, key, vals in (("SP1", "dbeta", P.E34_DB), ("SP2", "beta0", P.E9_B0)):
        if not os.path.exists(os.path.join(P.DATA, fam + "_summary.csv")):
            continue
        rows = read_sum(fam)
        for v in vals:
            rr = [r for r in rows if abs(r[key] - v) < 1e-9]
            b0 = P.B0 if fam == "SP1" else v
            db = v if fam == "SP1" else 0.05
            bd = boundary(rr)
            mw = mf_window(b0, db)
            out.append((fam, v, bd, mw))
            f = lambda x, d=2: "-" if x is None else f"{x:.{d}f}"
            print(f"{fam} {key}={v:<6g} onset x0 = {f(bd['x0'])} +- {f(bd['x0_err'])} (n={bd['n_fit']}, A_sat {bd['A_sat']:.0f}); half-order {f(bd['half'])}; Q(max tau) {bd['Q_max']:.2f}; MF window {f(mw[0])}-{f(mw[1])}")
    with open(os.path.join(P.DATA, "boundary_protA.csv"), "w", newline="\n") as fh:
        fh.write("# onset_x0: zero of the linear fit of |A| vs tau/N for 0.2 A_sat <= A <= 0.8 A_sat; half: tau/N where Q reaches 0.5 Q(tau_max); MF window = (last all-locked, first following) tau/N, IC L\nfamily,value,onset_x0,onset_err,n_fit,half_order,A_sat,Q_max,mf_lo,mf_hi\n")
        for fam, v, bd, mw in out:
            g = lambda x: "" if x is None else f"{x:.4g}"
            fh.write(f"{fam},{v},{g(bd['x0'])},{g(bd['x0_err'])},{bd['n_fit']},{g(bd['half'])},{bd['A_sat']:.4g},{bd['Q_max']:.4g},{g(mw[0])},{g(mw[1])}\n")
