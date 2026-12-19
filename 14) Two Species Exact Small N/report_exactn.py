"""report_exactn.py - stage 14 report tests R1-R8 from the scan CSVs (EXACTN_2SPECIES.md Part D).
Called by test_exactn.py; `py -3.12 report_exactn.py` prints the same lines.
"""

import os

for _v in ("OMP_NUM_THREADS", "MKL_NUM_THREADS", "OPENBLAS_NUM_THREADS"):
    os.environ.setdefault(_v, "1")

import numpy as np

import exactn as X


def local_extrema(y):
    s = np.sign(np.diff(y))
    s = s[s != 0]
    return int(np.sum(s[1:] != s[:-1]))


def limits():
    """(N, db) -> (spread tau->0, spread tau->inf) from the XS15 header."""
    out = {}
    with open(os.path.join(X.DATA, "XS15_floquet_scan.csv")) as f:
        for line in f:
            if line.startswith("# N = ") and "spread(tau->0)" in line:
                N = int(line.split("N = ")[1].split(",")[0])
                db = float(line.split("dbeta = ")[1].split(":")[0])
                s0 = float(line.split("spread(tau->0) = ")[1].split(",")[0])
                si = float(line.split("spread(tau->inf) = ")[1])
                out[(N, db)] = (s0, si)
    return out


def r1_r2(xs):
    lim = limits()
    r1, r2 = [], []
    for N in (4, 6, 8, 10):
        for db in X.DBETAS:
            m = (xs["N"] == N) & (xs["dbeta"] == db)
            x, s = xs["tau_over_N"][m], xs["spread"][m]
            A = np.abs(xs["A1"][m]) / N ** 2                             # magnitude; the sign is reported below
            s0, si = lim[(N, db)]
            r1.append(f"N{N} db{db}: spread {s[0]:.4f}->{s[-1]:.4f} (tau/N {x[0]:.2g}->{x[-1]:.3g}; limits {s0:.4f}, "
                      f"{si:.4f}), extrema {local_extrema(s)}")
            j = int(np.argmax(A))
            r2.append(f"N{N} db{db}: A/N^2 max {A[j]:.3e} at tau/N {x[j]:.3g}" + (" (grid edge)" if j in (0, len(A) - 1) else ""))
    zs = X.read_csv("XS15_area_zero.csv")
    r2.append("area sign change (loop reversal) tau*/N: " + ", ".join(
        f"N{int(n)} db{d} {x:.2f}" for n, d, x in zip(zs["N"], zs["dbeta"], zs["tau_star_over_N"]))
        + " (N = 4: none up to 50); KMC N = 200 one-lobe onset 6.64 +- 0.02 (db 0.1), 7.41 +- 0.12 (0.05)")
    return "; ".join(r1), "; ".join(r2)


def r3():
    sp = X.read_csv("XS16_static_spectra.csv")
    out = []
    for beta in (0.275, 0.2675):
        for N in (4, 5, 6, 7, 8, 10):
            m = (sp["beta"] == beta) & (sp["N"] == N)
            lam = sp["re"][m] + 1j * sp["im"][m]
            fc = X.first_complex(lam)
            real2 = abs(lam[1].imag) < 1e-9 and abs(lam[2].imag) < 1e-9
            txt = f"b{beta} N{N}: E1 {-lam[1].real:.4g}, E2 {-lam[2].real:.4g} (both real: {real2})"
            if fc:
                txt += f", first complex pair mode {fc[0]}: gamma {fc[1]:.4g}, omega {fc[2]:.4g}, Q {fc[3]:.2f}"
            out.append(txt)
    return "; ".join(out)


def r4(xs):
    out = []
    for N in (6, 8, 10):
        for db in X.DBETAS:
            m = (xs["N"] == N) & (xs["dbeta"] == db)
            x = xs["tau_over_N"][m]
            e1r, e1i = xs["eta2_re"][m], xs["eta2_im"][m]                   # eta1 = +1 (periodic state), eta2 = slowest
            neg = np.all((e1r < 0) & (np.abs(e1i) < 1e-9))
            cx = np.zeros(m.sum(), bool)
            for j in range(3, 7):
                im = xs[f"eta{j}_im"][m]
                re = xs[f"eta{j}_re"][m]
                cx |= (np.abs(im) > 1e-9) & (np.hypot(re, im) > 1e-6)
            rng = f"{x[cx].min():.2g}-{x[cx].max():.3g}" if cx.any() else "none"
            rate = -2 * np.log(np.abs(e1r)) / xs["tau"][m]
            out.append(f"N{N} db{db}: slowest eta real negative at all tau: {neg}; rate -2ln|eta|/tau {rate[0]:.4g}"
                       f"->{rate[-1]:.4g}; complex eta (|eta| > 1e-6) at tau/N {rng}")
    return "; ".join(out)


def r5():
    p = X.read_csv("XS16_pulse.csv")
    out = []
    for N in (6, 7, 8):
        m = p["N"] == N
        t, dn, d = p["t"][m], p["dn1"][m], p["d"][m]
        txt = f"N{N}: extrema dn1 {local_extrema(dn)}, d {local_extrema(d)}; dn1 max {dn.max():.3g} at t {t[np.argmax(dn)]:.0f}"
        cx = p["dn1_complex_modes"][m]
        if np.all(np.isfinite(cx)):
            txt += f"; complex-mode part max {np.max(np.abs(cx)):.2e} ({np.max(np.abs(cx)) / np.max(np.abs(dn)):.1%} of max|dn1|)"
        out.append(txt)
    return "; ".join(out)


def kmc_flux(tag, N):
    cr = X.cround()
    res = cr.flux_summary(tag, N)
    return res


def r6():
    f = X.read_csv("XS17_flux_summary.csv")
    m = f["beta"] == 0.275
    N, g1, g2, gc, pk = f["N"][m], f["leg1"][m], f["leg2"][m], f["corner"][m], f["peak"][m]
    sel = N >= 6
    slope, icpt = np.polyfit(np.log(N[sel]), np.log(np.abs(g1[sel])), 1)
    ps, pi = np.polyfit(np.log(N[sel]), np.log(pk[sel]), 1)
    g50 = np.exp(icpt) * 50 ** slope
    txt = "; ".join(f"N{int(n)}: G1 {a:.3e}, G2 {b:.3e}, corner {c:.2e}, peak {p:.3e}" for n, a, b, c, p in zip(N, g1, g2, gc, pk))
    txt += (f"; fit N 6-10 |G1| ~ N^{slope:.2f}, extrapolated N = 50: {g50:.2e} (KMC stage 13: 2.22e-04 +- 2.0e-05); "
            f"peak ~ N^{ps:.2f}")
    for b in (0.265, 0.285):
        mm = f["beta"] == b
        txt += f"; b{b} N10: G1 {f['leg1'][mm][0]:.3e}, G2 {f['leg2'][mm][0]:.3e}"
    return txt


def r7():
    out = []
    for tag, N in (("b0.275_N50", 50), ("b0.275_N200", 200)):
        try:
            cr = X.cround()
            outs = cr.flux_runs(tag)
        except Exception as exc:                                         # data not on disk
            out.append(f"{tag}: not available ({exc.__class__.__name__})")
            continue
        oms = []
        for o in outs:
            T = float(o["header"]["T"])
            oms.append(cr.flux_fields(cr.flux(o), N, T)[3])
        oms = np.array(oms)
        n = len(oms)
        mean = oms.mean(axis=0)
        var = oms.var(axis=0, ddof=1) / n
        sym = mean + mean.T
        vs = var + var.T
        iu = np.triu_indices(N + 2, 1)
        ok = vs[iu] > 0
        chi2 = np.sum(sym[iu][ok] ** 2 / vs[iu][ok])
        asym = mean - mean.T
        chi2a = np.sum(asym[iu][ok] ** 2 / vs[iu][ok])
        out.append(f"{tag}: symmetric part chi2/dof {chi2 / ok.sum():.3f} (dof {ok.sum()}), antisymmetric part chi2/dof "
                   f"{chi2a / ok.sum():.3f}")
    return "; ".join(out)


def r8():
    t = X.read_csv("XS38_three_state.csv")
    out = []
    for N in (4, 6, 8, 10):
        for db in X.DBETAS:
            m = (t["N"] == N) & (t["dbeta"] == db)
            x = t["tau_over_N"][m]
            parts = []
            for kind in ("spec", "flux"):
                good = (np.abs(t[f"{kind}_amp"][m] / t["exact_amp"][m] - 1) < 0.1) & \
                       (np.abs(t[f"{kind}_phase"][m] - t["exact_phase"][m]) < 0.1)
                parts.append(f"{kind} within 10 %/0.1 rad at tau/N " + (f"{x[good].min():.2g}-{x[good].max():.3g} ({good.sum()}/{good.size})" if good.any() else "none"))
            for kind in ("spec", "flux"):
                ea = np.abs(t[f"{kind}_amp"][m] / t["exact_amp"][m] - 1)
                ep = np.abs(t[f"{kind}_phase"][m] - t["exact_phase"][m])
                parts.append(f"{kind} median |amp err| {np.median(ea):.0%}, max {ea.max():.0%}, median |lag err| "
                             f"{np.median(ep):.2f} rad")
            j = int(np.argmax(t["exact_phase"][m]))
            js = int(np.argmax(t["spec_phase"][m]))
            out.append(f"N{N} db{db}: " + ", ".join(parts) + f"; peak lag exact {t['exact_phase'][m][j]:.3f} rad at tau/N "
                       f"{x[j]:.3g}, spectral model {t['spec_phase'][m][js]:.3f} at {x[js]:.3g}")
    return "; ".join(out)


def reports():
    xs = X.read_csv("XS15_floquet_scan.csv")
    a, b = r1_r2(xs)
    return [("R1", "E15 spread vs tau, N = 4-10, both dbeta: end values, limits, local extrema", a),
            ("R2", "E15 one-lobe area A/N^2: maximum and its tau/N", b),
            ("R3", "E16 static spectrum: slowest rates, first complex pair (rank, gamma, omega, Q)", r3()),
            ("R4", "E16 half-period map: slowest eta sign, rate, complex eta range", r4(xs)),
            ("R5", "E16 exact pulse response: extrema, complex-mode weight", r5()),
            ("R6", "E17 exact circulation vs N, power law, extrapolation to N = 50", r6()),
            ("R7", "E17 KMC (stage 13 SC6) symmetric part of the curl field vs noise (exact field is antisymmetric)", r7()),
            ("R8", "E38 three-state model vs exact chain: d response amplitude and lag", r8())]


if __name__ == "__main__":
    for tid, desc, txt in reports():
        print(tid, desc, "\n   ", txt.replace("; ", "\n    "))
