"""test_meanfield.py - stage 11 tests ([MF] Part E), report data/test_report_meanfield.md.

Step 1 of [MF] Part J: M1-M4, M8-M11, M13-M15, M40, M45 (MS2 part).
Kinds: exact (identity to round-off), conv, xcheck (Part F prototype values; a failure means one
of the two codes is wrong), sanity, report (no pass/fail).

  python test_meanfield.py            all step-1 tests, writes the report
  python test_meanfield.py M9 M10     only these tests, printed, no report written
"""

import importlib.util
import math
import os
import platform
import re
import sys
import time

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))


def load(name, path):
    spec = importlib.util.spec_from_file_location(name, path)
    module = importlib.util.module_from_spec(spec)
    sys.modules[name] = module
    spec.loader.exec_module(module)
    return module


MF = load("meanfield", os.path.join(HERE, "meanfield.py"))
REPORT = os.path.join(MF.DATA, "test_report_meanfield.md")
ROWS = []
MS2 = {}                # MS2 results by (N, beta1, beta2, branch)


def report(test, kind, what, expected, measured, ok):
    """One row; ok = True / False, or None for a 'report' row."""
    verdict = "report" if ok is None else ("pass" if ok else "FAIL")
    ROWS.append((test, kind, what, expected, measured, verdict))
    print(f"{test:5s} {kind:7s} {verdict:6s} {what} | expected {expected} | measured {measured}")


def printed_tol(ref):
    """Half a unit of the last printed decimal of a reference value given as a string."""
    d = len(ref.split(".")[1]) if "." in ref else 0
    return 0.5 * 10.0 ** (-d)


def xcheck(test, what, ref, value):
    tol = printed_tol(ref)
    report(test, "xcheck", what, f"{ref} (prototype, +-{tol:.0e})", f"{value:.12g} (diff {value - float(ref):+.1e})",
           abs(value - float(ref)) <= tol)


def art(b1, b2):
    return MF.article_rates(b1, b2)


# =============================================================================
# E.1 closed form
# =============================================================================

def test_M1():
    J = MF.J_onespecies
    pts = [((0.2, 0.6), 0.2 * 0.8, "ld"), ((0.8, 0.3), 0.3 * 0.7, "hd"), ((0.7, 0.9), 0.25, "mc"),
           ((0.3, 0.3), 0.3 * 0.7, "ld"), ((0.1, 0.4), 0.1 * 0.9, "ld"), ((2.0, 0.45), 0.45 * 0.55, "hd")]
    err = max(abs(J(*ab) - v) for ab, v, _ in pts)
    lab = all(MF.phase_onespecies(*ab) == ph for ab, _, ph in pts)
    report("M1", "exact", "J(a,b) in LD, HD, MC and on a = b (6 points), phase labels",
           "<= 1e-15, labels right", f"{err:.1e}, labels {'right' if lab else 'WRONG'}", err <= 1e-15 and lab)
    worst = 0.0
    for b in (0.6, 0.9, 1.5):                         # a = 1/2: LD formula = MC value
        worst = max(worst, abs(J(0.5, b) - 0.25), abs(0.5 * 0.5 - J(0.5, b)))
    for a in (0.6, 1.0, 2.0):                         # b = 1/2: HD formula = MC value
        worst = max(worst, abs(J(a, 0.5) - 0.25), abs(0.5 * 0.5 - J(a, 0.5)))
    for a in (0.05, 0.2, 0.4, 0.49):                  # a = b < 1/2: LD formula = HD formula
        worst = max(worst, abs(J(a, a) - a * (1 - a)), abs(J(a, a) - a * (1 - a)))
    side = 0.0                                        # one-sided limits, eps = 1e-9
    for a, b in [(0.5, 0.8), (0.8, 0.5), (0.3, 0.3), (0.5, 0.5)]:
        for da, db in [(1e-9, 0), (-1e-9, 0), (0, 1e-9), (0, -1e-9)]:
            side = max(side, abs(J(a + da, b + db) - J(a, b)))
    report("M1", "exact", "continuity: both adjacent formulas at a = 1/2, b = 1/2, a = b",
           "<= 1e-15", f"{worst:.1e}", worst <= 1e-15)
    report("M1", "exact", "continuity: |J(boundary +- 1e-9) - J(boundary)| (4 boundary points)",
           "<= 1e-8 (O(eps))", f"{side:.1e}", side <= 1e-8)


def grid_40():
    return [(a, b) for a in np.linspace(0.05, 2.0, 40) for b in np.linspace(0.01, 2.0, 40)]


def test_M2():
    worst, nb, nvalid0 = 0.0, 0, 0
    for a, b in grid_40():
        sols = MF.closed_form(a, a, b, b)
        nb += len(sols)
        worst = max(worst, max(s["residual"] for s in sols))
        nvalid0 += not any(s["valid"] for s in sols)
    report("M2", "exact", "back-substitution residual of every returned branch, 40 x 40 (alpha, beta), "
           "alpha in [0.05, 2], beta in [0.01, 2]", "<= 1e-13", f"{worst:.1e} ({nb} branches)", worst <= 1e-13)
    report("M2", "report", "grid points without any valid branch", "0 expected", f"{nvalid0} of 1600", None)
    # Part F closed-form rows (alpha = 1, delta = gamma = 1)
    rows = [((0.275, 0.275), "hd-ld", "hd-ld at beta = 0.275",
             (("J1", "0.199375"), ("J2", "0.1264693183"), ("a1s", "0.3024208395"), ("a2s", "0.1485306817"))),
            ((0.2675, 0.2675), "hd-ld", "hd-ld at beta = 0.2675", (("a1s", "0.29819"),)),
            ((0.175, 0.375), "hd-ld", "static (0.175, 0.375), species 1 dominant",
             (("J1", "0.144375"), ("J2", "0.0832951062"), ("a1s", "0.3939341285"), ("a2s", "0.0917048938"))),
            ((0.225, 0.325), "hd-ld", "static (0.225, 0.325), species 1 dominant",
             (("J1", "0.174375"), ("J2", "0.1053408431"), ("a1s", "0.3497989273"), ("a2s", "0.1196591569"))),
            ((0.375, 0.175), "hd-ld", "after the switch, (0.375, 0.175), species 1 still HD", (("a1s", "0.1985411189"),)),
            ((0.325, 0.225), "hd-ld", "after the switch, (0.325, 0.225), species 1 still HD", (("a1s", "0.2519065329"),))]
    for (b1, b2), lab, what, vals in rows:
        s = MF.pick_branch(MF.closed_form(1.0, 1.0, b1, b2), lab)
        for key, ref in vals:
            name = {"a1s": "alpha1*", "a2s": "alpha2*"}.get(key, key)
            xcheck("M2", f"{what}: {name}", ref, s[key])


def u_roots(beta):
    """Positive roots of beta u^2 + (beta - 1) u + beta = 0 (asymmetric ld-ld, A.2)."""
    disc = (beta - 1) ** 2 - 4 * beta ** 2
    if disc < 0:
        return []
    return [((1 - beta) - np.sqrt(disc)) / (2 * beta), ((1 - beta) + np.sqrt(disc)) / (2 * beta)]


def ldld(beta):
    return [s for s in MF.closed_form(1.0, 1.0, beta, beta) if s["label"] == "ld-ld"]


def test_M3():
    from scipy.optimize import brentq
    below = [0.25, 0.30, 0.32, 0.33, 1 / 3 - 1e-4, 1 / 3 - 1e-6]
    worst, counts, admissible = 0.0, [], []
    for b in below:
        asym = [s for s in ldld(b) if not s["symmetric"]]
        counts.append(len(asym))
        ur = u_roots(b)
        # a root u gives alpha1* = b/(b + u^2), alpha2* = b/(b + u^-2): an LD solution
        # (both alpha* <= 1/2) only if b <= u^2 <= 1/b
        admissible.append(sum(1 for u in ur if b <= u * u <= 1 / b))
        for s in asym:
            u = np.sqrt(s["J2"] / s["J1"])
            worst = max(worst, min(abs(u - q) for q in ur))
    report("M3", "exact", "asymmetric ld-ld roots below the pitchfork vs the u-equation (beta = 0.25, 0.30, "
           "0.32, 0.33, 1/3 - 1e-4, 1/3 - 1e-6): count = number of u-roots with both alpha* <= 1/2",
           f"counts {admissible}, |du| <= 1e-10", f"{counts}, |du| = {worst:.1e}",
           counts == admissible and worst <= 1e-10)
    above = [1 / 3 + 1e-6, 1 / 3 + 1e-4, 0.34, 0.40, 0.6, 0.9]
    n_above = [len(ldld(b)) for b in above]
    sym_ok = all(ldld(b)[0]["symmetric"] for b in above if ldld(b))
    report("M3", "exact", "above the pitchfork (1/3 + 1e-6, 1/3 + 1e-4, 0.34, 0.40, 0.6, 0.9): ld-ld roots",
           "1 each, symmetric (u-equation: none for beta > 1/3)", f"{n_above}, symmetric {sym_ok}",
           all(n == 1 for n in n_above) and sym_ok)
    # beta_HL two ways
    f = lambda b: MF.pick_branch(MF.closed_form(1.0, 1.0, b, b), "hd-ld")["a1s"] - b
    b_hl = brentq(f, 0.30, 1 / 3 - 1e-9, xtol=1e-16, rtol=8.9e-16)
    s = brentq(lambda s: s ** 4 + s ** 3 - 1, 0.5, 1.0, xtol=1e-16, rtol=8.9e-16)
    report("M3", "exact", "beta_HL from alpha1*(hd-ld) = beta (brentq) vs 1 - s^2, s^4 + s^3 = 1",
           "<= 1e-10", f"{b_hl:.13f} vs {1 - s * s:.13f} (diff {b_hl - (1 - s * s):.1e})",
           abs(b_hl - (1 - s * s)) <= 1e-10)
    report("M3", "xcheck", "beta_HL vs the prototype", "0.328956393296 (+-1e-10)",
           f"{b_hl:.12f} (diff {b_hl - 0.328956393296:+.1e})", abs(b_hl - 0.328956393296) <= 1e-10)
    xcheck("M3", "s (s^4 + s^3 = 1)", "0.8191725134", s)
    vb = MF.pick_branch(MF.closed_form(1, 1, b_hl - 1e-6, b_hl - 1e-6), "hd-ld")["valid"]
    va = MF.pick_branch(MF.closed_form(1, 1, b_hl + 1e-6, b_hl + 1e-6), "hd-ld")["valid"]
    report("M3", "exact", "hd-ld validity at beta_HL -+ 1e-6", "valid, invalid", f"{vb}, {va}", vb and not va)
    win = {b: [x["valid"] for x in ldld(b) if not x["symmetric"]] for b in (0.30, 0.328, 0.329, 0.331, 0.333)}
    ok = (not any(win[0.30]) and not any(win[0.328]) and all(win[0.329]) and all(win[0.331])
          and all(win[0.333]))
    report("M3", "exact", "asymmetric ld-ld valid only in the window beta_HL < beta < 1/3 "
           "(beta = 0.30, 0.328, 0.329, 0.331, 0.333)", "F, F, T, T, T",
           ", ".join("T" if all(v) and v else "F" for v in win.values()), ok)


def swapped(sol):
    return {"label": "-".join(sol["phases"][::-1]), "J1": sol["J2"], "J2": sol["J1"],
            "a1s": sol["a2s"], "a2s": sol["a1s"], "rho1": sol["rho2"], "rho2": sol["rho1"],
            "valid": sol["valid"], "root_cond": sol["root_cond"]}


def test_M4():
    rng = np.random.default_rng(20261216)
    sets = [(a, a, b, b) for a, b in grid_40()]
    sets += [tuple(x) for x in np.c_[rng.uniform(0.05, 2, (500, 2)), rng.uniform(0.01, 2, (500, 2))]]
    worst, unmatched, n, worst_ratio, worst_cond, at = 0.0, 0, 0, 0.0, 0.0, None
    for a1, a2, b1, b2 in sets:
        A = [swapped(s) for s in MF.closed_form(a1, a2, b1, b2)]
        B = MF.closed_form(a2, a1, b2, b1)
        n += len(A)
        if len(A) != len(B):
            unmatched += abs(len(A) - len(B))
        for s in A:
            cand = [t for t in B if t["label"] == s["label"] and t["valid"] == s["valid"]]
            if not cand:
                unmatched += 1
                continue
            d, t = min(((max(abs(s[k] - t[k]) for k in ("J1", "J2", "a1s", "a2s", "rho1", "rho2")), t)
                        for t in cand), key=lambda z: z[0])
            cond = max(s["root_cond"], t["root_cond"])
            ratio = d / (1e-14 * max(1.0, cond))
            worst, worst_cond = max(worst, d), max(worst_cond, cond)
            if ratio > worst_ratio:
                worst_ratio, at = ratio, (d, cond, (a1, a2, b1, b2))
    report("M4", "exact", "CP: closed_form(a2, a1, b2, b1) = species-swapped closed_form(a1, a2, b1, b2), "
           "all branches; 1600 symmetric grid points + 500 random rate sets; per-root tolerance "
           "1e-14 max(1, ||J^-1||) (user decision 2026-12-16)",
           "all matched, diff <= 1e-14 max(1, ||J^-1||)",
           f"{n} branches, {unmatched} unmatched; max diff {worst:.1e}; worst diff/tolerance {worst_ratio:.2f} "
           f"(diff {at[0]:.1e}, ||J^-1|| = {at[1]:.3g} at {tuple(round(float(v), 4) for v in at[2])}); "
           f"worst ||J^-1|| over all matched roots {worst_cond:.3g}", unmatched == 0 and worst_ratio <= 1.0)


# =============================================================================
# E.2 lattice mean field, static
# =============================================================================

def random_state(rng, N):
    w = rng.dirichlet([1.0, 1.0, 1.0], N)
    return np.concatenate((w[:, 0], w[:, 1]))


def random_rates(rng):
    return MF.Rates(*rng.uniform(0.1, 2.0, 7))


def test_M8():
    rng = np.random.default_rng(8)
    worst = 0.0
    for N in (1, 7, 50):
        for _ in range(10):
            r, x = random_rates(rng), random_state(rng, N)
            dx, J1, J2 = MF.rhs(x, N, r)
            worst = max(worst, abs(dx[:N].sum() - (J1[0] - J1[N])), abs(dx[N:].sum() - (J2[N] - J2[0])))
    report("M8", "exact", "telescoping sum dp = J1_0 - J1_N, sum dm = J2_N - J2_0 (N = 1, 7, 50; "
           "10 random states and rate sets each)", "<= 1e-14", f"{worst:.1e}", worst <= 1e-14)


M9_RATES = [MF.Rates(1.0, 1.0, 0.275, 0.275, 1.0, 1.0, 1.0),
            MF.Rates(0.7, 1.3, 0.2, 0.45, 0.5, 1.0, 1.0),
            MF.Rates(1.5, 0.3, 0.9, 0.1, 2.0, 0.8, 1.2)]


def test_M9():
    worst = 0.0
    for r in M9_RATES:
        x, info = MF.newton(MF.flat_start(1, 0.3, 0.3), 1, r)
        ex = MF.X2.solve(1, r, method="lu")
        o = MF.observables(x, 1, r)
        worst = max(worst, abs(x[0] - ex["rho1"][0]), abs(x[1] - ex["rho2"][0]),
                    abs(o["J1"] - ex["J1"]), abs(o["J2"] - ex["J2"]))
    report("M9", "exact", "N = 1 mean field = exact master equation (p, m, J1, J2); 3 rate sets incl. "
           "alpha1 != alpha2, delta != 1, gamma1 != gamma2", "<= 1e-12", f"{worst:.1e}", worst <= 1e-12)


def test_M10():
    r = MF.Rates(1.0, 1.0, 1.0, 1.0, 2.0, 1.0, 1.0)
    worst, wex = 0.0, 0.0
    for N in (2, 5, 20, 50):
        x, info = MF.newton(MF.flat_start(N, 0.2, 0.5), N, r)
        worst = max(worst, np.max(np.abs(x - 1.0 / 3.0)))
        if N <= 5:
            ex = MF.X2.solve(N, r, method="lu")
            wex = max(wex, np.max(np.abs(x[:N] - ex["rho1"])), np.max(np.abs(x[N:] - ex["rho2"])))
    report("M10", "exact", "delta = 2, alpha = beta = gamma = 1: fixed point (Newton from p = 0.2, m = 0.5) "
           "p = m = 1/3 (N = 2, 5, 20, 50)", "<= 1e-12", f"{worst:.1e}", worst <= 1e-12)
    report("M10", "exact", "same = exact uniform measure (E13), rho1, rho2 (N = 2, 5)", "<= 1e-12",
           f"{wex:.1e}", wex <= 1e-12)


def recursion_profile(N, a, b, J, direction):
    """Independent one-species mean-field path: forward p_{i+1} = 1 - J/p_i from p_1 = 1 - J/a,
    or backward p_i = J/(1 - p_{i+1}) from p_N = J/b. None if the profile leaves (0, 1)."""
    p = np.empty(N)
    if direction == "forward":
        p[0] = 1.0 - J / a
        for i in range(N - 1):
            if not 0.0 < p[i] < 1.0:
                return None
            p[i + 1] = 1.0 - J / p[i]
    else:
        p[N - 1] = J / b
        for i in range(N - 2, -1, -1):
            if not 0.0 < p[i + 1] < 1.0:
                return None
            p[i] = J / (1.0 - p[i + 1])
    return p if np.all((p > 0) & (p < 1)) else None


def recursion_solve(N, a, b, direction):
    """J by brentq on the opposite boundary condition (exit b p_N = J forward, entry a(1 - p_1) = J
    backward); a profile that leaves (0, 1) counts as negative mismatch."""
    from scipy.optimize import brentq

    def mismatch(J):
        p = recursion_profile(N, a, b, J, direction)
        if p is None:
            return -1.0
        return b * p[-1] - J if direction == "forward" else a * (1.0 - p[0]) - J

    Js = np.linspace(1e-6, 0.3, 3001)
    m = np.array([mismatch(J) for J in Js])
    k = np.nonzero((m[:-1] > 0) & (m[1:] <= 0))[0]
    if len(k) != 1:
        return None, len(k)
    J = brentq(mismatch, Js[k[0]], Js[k[0] + 1], xtol=1e-18, rtol=8.9e-16, maxiter=500)
    return recursion_profile(N, a, b, J, direction), 1


def test_M11():
    rng = np.random.default_rng(11)
    worst_inv = 0.0
    for N in (10, 100, 1000):
        r = MF.Rates(1.0, 0.0, 0.275, 0.6, 1.0, 1.0, 1.0)
        x = np.concatenate((rng.uniform(0, 1, N), np.zeros(N)))
        worst_inv = max(worst_inv, np.max(np.abs(MF.f_rhs(x, N, r)[N:])))
    report("M11", "exact", "alpha2 = 0: dm/dt at m = 0 (random p, N = 10, 100, 1000)", "= 0 exactly",
           f"{worst_inv:.1e}", worst_inv == 0.0)
    anchors = [((1.0, 0.275), "forward", "HD"), ((0.2, 0.6), "backward", "LD"), ((0.75, 0.75), "forward", "MC")]
    for (a, b), direction, phase in anchors:
        r = MF.Rates(a, 0.0, b, 1.0, 1.0, 1.0, 1.0)
        J_inf, rho_inf = MF.X1.large_N_limits(a, b)
        sols = [s for s in MF.closed_form(a, 0.0, b, 1.0) if s["valid"]]
        dcf = min(max(abs(s["J1"] - J_inf), abs(s["rho1"] - rho_inf)) for s in sols) if sols else np.inf
        report("M11", "exact", f"({a}, {b}) {phase}: closed form (alpha2 = 0) = tasep1_exact.large_N_limits "
               f"(J, bulk density)", "<= 1e-14", f"{dcf:.1e} ({len(sols)} valid branch)", dcf <= 1e-14)
        for N in (10, 100, 1000):
            x, info = MF.newton(MF.flat_start(N, rho_inf, 0.0), N, r)
            used = direction
            p_rec, nroots = recursion_solve(N, a, b, direction)
            if p_rec is None and phase == "MC":
                used = "backward"
                p_rec, nroots = recursion_solve(N, a, b, used)
            if p_rec is None:
                report("M11", "exact", f"({a}, {b}) {phase}, N = {N}: lattice MF = scalar recursion",
                       "<= 1e-12", f"recursion ill-conditioned ({nroots} sign changes of the mismatch, "
                       f"both directions)", None if phase == "MC" and N > 100 else False)
                continue
            # conditioning of the recursion: it holds J_i = J on every bond by construction, except
            # the far boundary, which brentq on J can only meet to the precision that the
            # amplification of dJ along the lattice allows; its spread = how well it is solved
            Jb = np.r_[a * (1 - p_rec[0]), p_rec[:-1] * (1 - p_rec[1:]), b * p_rec[-1]]
            spread = Jb.max() - Jb.min()
            Jn = np.r_[a * (1 - x[0]), x[:N - 1] * (1 - x[1:N]), b * x[N - 1]]
            if spread > 1e-12 and phase == "MC" and N > 100:
                report("M11", "exact", f"({a}, {b}) {phase}, N = {N}: lattice MF = scalar recursion", "<= 1e-12",
                       f"not tested: recursion ill-conditioned (forward and backward); its own bond-current "
                       f"spread {spread:.1e} (Newton state {Jn.max() - Jn.min():.1e}); difference "
                       f"{np.max(np.abs(x[:N] - p_rec)):.1e}. MC tested at N <= 100 (user decision)", None)
                continue
            d = np.max(np.abs(x[:N] - p_rec))
            report("M11", "exact", f"({a}, {b}) {phase}, N = {N}: lattice MF (Newton, m = 0 kept: "
                   f"max m = {np.max(np.abs(x[N:])):.0e}) = scalar recursion ({used})", "<= 1e-12",
                   f"{d:.1e}", d <= 1e-12 and np.max(np.abs(x[N:])) == 0.0)


def ms2(N, b1, b2, branch):
    if not MS2:
        for res in MF.run_family("MS2"):
            N_, b1_, b2_, br_, _ = res["case"]
            MS2[(N_, b1_, b2_, br_)] = res
    return MS2[(N, b1, b2, branch)]


def test_M13():
    for key, what in [((200, 0.275, 0.275, "hd-ld"), "hd-ld at 0.275, N = 200: Newton vs ODE"),
                      ((20, 0.275, 0.275, "sym"), "symmetric at 0.275, N = 20: Newton vs symmetric subspace"),
                      ((40, 0.275, 0.275, "sym"), "symmetric at 0.275, N = 40: Newton vs symmetric subspace"),
                      ((200, 0.40, 0.40, "sym"), "LD (symmetric) at 0.40, N = 200: Newton vs ODE"),
                      ((200, 2.0, 2.0, "sym"), "MC at beta = 2, N = 200: Newton vs ODE"),
                      ((200, 0.175, 0.375, "hd-ld"), "D.2 rates (0.175, 0.375), N = 200: Newton vs ODE")]:
        res = ms2(*key)
        q = res["route"]
        report("M13", "exact", what, "||dx||_inf <= 1e-10",
               f"{q['dx_vs_newton']:.1e} (Newton res {res['newton']['residual']:.0e}, "
               f"{res['newton']['iterations']} it.; {q['route']} res {q['residual']:.1e} at t = {q['time']:.0f}, "
               f"stop: {q['status']}; estimate res/|lambda_slow| = {q['err_estimate']:.1e}, "
               f"|lambda_slow| = {res['stability']['lam_slow']:.2e})", q["dx_vs_newton"] <= 1e-10)
    res = ms2(50, 0.275, 0.275, "sym")
    q = res["route"]
    ev = [t for t in sym_spectrum(50) if t[1] == "even" and t[0].real > 0]
    report("M13", "report", "symmetric at 0.275, N = 50: Newton vs symmetric subspace (route 3 cannot converge: "
           "the state is unstable inside its own subspace for N >= 46; user decision 2026-12-16)", "-",
           f"||dx|| {q['dx_vs_newton']:.1e}, {q['route']} res {q['residual']:.1e} at t = {q['time']:.0f} "
           f"(stop: {q['status']}); CP-even unstable eigenvalues " + ", ".join(fmt_c(z) for z, _ in ev)
           + f"; growth rate by time integration {growth(50, 12000.0):.4e} (N = 50) and "
           f"{growth(200, 16000.0):.4e} (N = 200) vs Re lambda {ev[0][0].real:.4e} (N = 50), "
           f"{[t for t in sym_spectrum(200) if t[1] == 'even'][0][0].real:.4e} (N = 200)", None)
    res = ms2(200, 0.275, 0.275, "hd-ld")
    o, cf = res["obs"], res["closed_form"]
    xcheck("M13", "N = 200, beta = 0.275, hd-ld: n1/N", "0.719552065", o["n1"] / 200)
    xcheck("M13", "N = 200, beta = 0.275, hd-ld: n2/N", "0.150616522", o["n2"] / 200)
    dJ = max(abs(o["J1"] - cf["J1"]), abs(o["J2"] - cf["J2"]))
    report("M13", "xcheck", "N = 200, beta = 0.275, hd-ld: J1, J2 = closed form (prototype: equal to 1e-12)",
           "<= 1e-12", f"{dJ:.1e} (J1 = {o['J1']:.12f}, J2 = {o['J2']:.12f})", dJ <= 1e-12)


def test_M14():
    rng = np.random.default_rng(14)
    worst = 0.0
    for N in (7, 50):
        for _ in range(3):
            r, x = random_rates(rng), random_state(rng, N)
            A = MF.jacobian(x, N, r).toarray()
            h = 1e-6
            F = np.empty_like(A)
            for j in range(2 * N):
                e = np.zeros(2 * N)
                e[j] = h
                F[:, j] = (MF.f_rhs(x + e, N, r) - MF.f_rhs(x - e, N, r)) / (2 * h)
            worst = max(worst, np.max(np.abs(A - F)) / np.max(np.abs(A)))
    report("M14", "exact", "analytic sparse Jacobian vs central difference (h = 1e-6), N = 7, 50, 3 random "
           "interior states and rate sets each", "rel. <= 1e-7", f"{worst:.1e}", worst <= 1e-7)


def fmt_c(z):
    return f"{z.real:+.3e}" + (f"{z.imag:+.3e}i" if abs(z.imag) > 1e-12 else "")


def test_M15():
    for key, exp_cls, what in [((200, 0.275, 0.275, "hd-ld"), "stable", "hd-ld at 0.275, N = 200"),
                               ((200, 0.40, 0.40, "sym"), "stable", "symmetric (LD) at 0.40, N = 200")]:
        st = ms2(*key)["stability"]
        report("M15", "exact", f"{what}: stability", exp_cls,
               f"{st['class']}, leading eigenvalue {fmt_c(st['lead'])} ({st['parity']})", st["class"] == exp_cls)
    unst = [t for t in sym_spectrum(200) if t[0].real > 1e-10]
    lead = unst[0]
    report("M15", "exact", "symmetric at 0.275, N = 200: unstable; the leading unstable mode is real and CP-odd "
           "(the symmetry-breaking mode); every other unstable mode listed (user decision 2026-12-16)",
           "leading unstable mode real, CP-odd", f"{len(unst)} unstable modes: "
           + "; ".join(f"{fmt_c(z)} {p}" for z, p in unst),
           abs(lead[0].imag) <= 1e-12 and lead[1] == "odd")
    cpx = [t for t in unst if abs(t[0].imag) > 1e-12]
    rho = 0.275 / 1.275
    vc = 1 - 2 * rho
    report("M15", "report", "hypothesis: period 2 pi/Im of the leading complex pair vs 2N/v_c, v_c = 1 - 2 rho, "
           "rho = alpha beta/(alpha + beta) of the symmetric state (prototype hint: about 703 at N = 200)", "-",
           f"N = 200: leading complex pair {fmt_c(cpx[0][0])} ({cpx[0][1]}), period {2 * np.pi / abs(cpx[0][0].imag):.1f}"
           f" vs 2N/v_c = {2 * 200 / vc:.1f} (rho = {rho:.6f}, v_c = {vc:.6f}); ratio "
           f"{2 * np.pi / abs(cpx[0][0].imag) / (2 * 200 / vc):.4f}", None)
    for key, what in [((200, 2.0, 2.0, "sym"), "MC at beta = 2, N = 200"),
                      ((200, 0.175, 0.375, "hd-ld"), "D.2 rates, species 1 dominant, N = 200")]:
        st = ms2(*key)["stability"]
        report("M15", "report", f"{what}: stability", "-",
               f"{st['class']}, leading eigenvalue {fmt_c(st['lead'])} ({st['parity']})", None)
    # ARPACK eigs vs dense: every eigenvalue eigs returns, tolerance max(1e-8, 10 kappa eps ||A||_2)
    # with kappa the condition number of the nearest dense eigenvalue (user decision 2026-12-16)
    for N in (100, 200):
        for b, br in ((0.275, "hd-ld"), (0.275, "sym")):
            r = art(b, b)
            cf = MF.pick_branch(MF.closed_form(1, 1, b, b), br)
            x, _ = MF.newton(MF.flat_start(N, cf["rho1"], cf["rho2"]), N, r)
            ss = MF.stability(x, N, r, dense=False)
            A = MF.jacobian(x, N, r).toarray()
            wd, kap, nA = MF.eig_condition(A)
            def compare(zs):
                items, ok = [], True
                for z in zs:
                    k = int(np.argmin(np.abs(wd - z)))
                    d = abs(wd[k] - z)
                    tol = max(1e-8, 10 * kap[k] * np.finfo(float).eps * nA)
                    ok &= d <= tol
                    items.append(f"{fmt_c(z)}: diff {d:.1e}, kappa {kap[k]:.2e}, tol {tol:.1e}")
                return "; ".join(items), bool(ok)
            zs = list(ss["eigs"]) + [ss["slow_eig"]]           # the shift-invert eigenvalue itself
            what = f"{br} at {b}, N = {N}; ||A||_2 = {nA:.3f}"
            crit = "each diff <= max(1e-8, 10 kappa eps ||A||_2)"
            if (br, N) == ("hd-ld", 200):                       # split row (user decision 2026-12-16, STOP 2)
                txt, ok = compare([zs[0], zs[-1]])
                report("M15", "exact", f"eigs (LR) and shift-invert vs dense eig, leading eigenvalue only, {what}",
                       crit, txt, ok)
                txt, _ = compare(zs[1:-1])
                kb = kap[np.argsort(-wd.real)[1:6]]
                report("M15", "report", f"eigs (LR) vs dense eig, the bulk eigenvalues, {what} (split row, user "
                       "decision 2026-12-16)", "-", txt + f"; dense kappa of the next five dense eigenvalues "
                       f"{kb.min():.1e} ... {kb.max():.1e}: the Jacobian is strongly non-normal (kappa ~1e8-1e17), "
                       "so the bulk spectrum is not computable in double precision by either solver", None)
            else:
                txt, ok = compare(zs)
                report("M15", "exact", f"eigs (k = 6, LR) and shift-invert lambda_slow vs dense eig, {what}",
                       crit, txt, ok)


GROWTH = {}


def growth(N, T):
    if (N, T) not in GROWTH:
        GROWTH[(N, T)] = growth_rate_even(N, T)
    return GROWTH[(N, T)]


def sym_spectrum(N, beta=0.275):
    """Eigenvalues of the symmetric state with their CP parity (exact block split, meanfield.cp_blocks)."""
    x, _, r = MF.state(N, beta, beta, "sym")
    e, o = MF.cp_blocks(MF.jacobian(x, N, r).toarray(), N)
    w = [(z, "even") for z in np.linalg.eigvals(e)] + [(z, "odd") for z in np.linalg.eigvals(o)]
    return sorted(w, key=lambda t: -t[0].real)


def growth_rate_even(N, T, seed=7):
    """Growth rate of a 1e-8 CP-even perturbation of the symmetric state at 0.275 under the
    symmetric-subspace dynamics (RK4, dt = 0.1, projection each step): slope of the log envelope
    (maxima over 1000-unit windows) after T/3. Independent of the eigen-solver."""
    r = art(0.275, 0.275)
    cf = MF.pick_branch(MF.closed_form(1, 1, 0.275, 0.275), "sym")
    xs, _ = MF.newton(MF.flat_start(N, cf["rho1"], cf["rho2"]), N, r)
    d = np.random.default_rng(seed).standard_normal(2 * N)
    d = 0.5 * (d + MF.cp_map(d))
    x = xs + d * 1e-8 / np.abs(d).max()
    ts, amp = [], []
    for k in range(int(T / 0.1)):
        x = MF.rk4_step(x, 0.1, N, r, MF.f_rhs(x, N, r))
        x = 0.5 * (x + MF.cp_map(x))
        if k % 50 == 0:
            ts.append(k * 0.1)
            amp.append(np.log(np.abs(x - xs).max()))
    ts, amp = np.array(ts), np.array(amp)
    c = np.arange(0.0, T, 1000.0)
    env = np.array([amp[(ts >= a) & (ts < a + 1000.0)].max() for a in c])
    return np.polyfit(c[c >= T / 3], env[c >= T / 3], 1)[0]


def test_M15_diag():
    """Diagnostic (report): the extra unstable modes of the symmetric state at 0.275."""
    rows = []
    for N in (20, 30, 40, 45, 46, 47, 48, 50, 100, 200):
        w = sym_spectrum(N)
        ev = [z for z, p in w if p == "even"][0]
        n_u = sum(1 for z, _ in w if z.real > 1e-10)
        rows.append(f"N={N}: {n_u} unstable, leading CP-even {fmt_c(ev)}")
    report("M15", "report", "symmetric state at 0.275: number of unstable modes and the leading CP-even "
           "eigenvalue vs N", "-", "; ".join(rows), None)
    for N, T in ((50, 12000.0), (200, 16000.0)):
        ev = [z for z, p in sym_spectrum(N) if p == "even"][0]
        g = growth(N, T)
        report("M15", "report", f"N = {N}: growth rate of a CP-even perturbation by time integration "
               f"(symmetric subspace, t = 0 ... {T:.0f}) vs Re of the leading CP-even eigenvalue", "-",
               f"{g:.4e} vs {ev.real:.4e} (period 2 pi/Im = {2 * np.pi / abs(ev.imag):.0f})", None)


# =============================================================================
# Step 2: E.1 (M5-M7), E.2 (M12, M16-M18), E.3 (M19-M21), E.4 (M22-M26)
# =============================================================================

CACHE = {}


def cached(name, fn):
    if name not in CACHE:
        CACHE[name] = fn()
    return CACHE[name]


def ms1_rows():
    return cached("ms1", MF.read_ms1)


def ms1_value(kind, alpha):
    v = [b for k, a, b, _, _ in ms1_rows() if k == kind and abs(a - alpha) < 1e-12]
    return v[0] if v else np.nan


def test_M5():
    """Phase diagram vs [EFGM-L] Fig. 1: by-eye overlay (check figure written by fig_meanfield.py)."""
    rows = ms1_rows()
    alphas = sorted({a for k, a, *_ in rows})
    fmt = lambda k, a: f"{ms1_value(k, a):.5f}" if np.isfinite(ms1_value(k, a)) else "none"
    pts = "; ".join(f"alpha = {a:g}: MC/LD {fmt('mc_ld', a)}, pitchfork {fmt('pitchfork', a)}, "
                    f"ld-ld/hd-ld {fmt('hl', a)}" for a in (0.5, 1.0, 2.0) if a in alphas)
    dp = max(abs(ms1_value("pitchfork", a) - ms1_value("pitchfork_analytic", a)) for a in alphas
             if np.isfinite(ms1_value("pitchfork", a)))
    report("M5", "exact", "MS1: LD/ld-ld boundary by bisection on the existence of asymmetric roots vs the "
           "analytic condition beta(1 - s)/alpha = 1 - 3 s, all alphas of MS1", "<= 1e-9", f"{dp:.1e}", dp <= 1e-9)
    report("M5", "report", "(alpha, beta) phase diagram vs [EFGM-L] Fig. 1 (PRL figure read by eye; check "
           "figure Ref Figures/EFGM-L_fig1_check.png)", "-", pts + "; " + M5_EYE, None)


M5_EYE = ("by eye: both published lines lie on ours within one line width (about 0.02 in alpha and beta) "
          "over the whole plane; the ld-ld window (0.329 < beta < 1/3 at alpha = 1) is drawn in the PRL as "
          "one thick line, as its caption says")


def test_M6():
    """[AHR] Eqs. (1.2)-(1.3): (-)_1 -> (0)_1 at beta(1 - h), (+)_L -> (0)_L at beta(1 + h), both
    entries alpha: an exit-rate asymmetry, i.e. closed_form(alpha, alpha, beta(1 + h), beta(1 - h))."""
    for b, ref in ((0.1, 0.2281), (0.05, 0.28096)):
        h = MF.h_crit(b)
        report("M6", "xcheck", f"h_crit at beta = {b}, alpha = 1 (spinodal of the unfavoured hd-ld state: "
               f"alpha1* = beta(1 + h)) vs [AHR] Sec. 4 (mean-field value quoted there)", f"{ref} within 1e-3",
               f"{h:.8f} (diff {h - ref:+.1e})", abs(h - ref) <= 1e-3)
    sets = MF.set_boundaries(1.0, MF.rates_ahr(0.1), np.geomspace(0.01, 2.0, 1000))
    report("M6", "report", "[AHR] Fig. 20 (h = 0.1): region boundaries at alpha = 1 (set of valid closed-form "
           "states changes; check figure Ref Figures/AHR_fig20_check.png)", "-",
           "; ".join(f"beta = {b:.5f}: {{{', '.join(lo)}}} -> {{{', '.join(hi)}}}" for b, lo, hi in sets)
           + "; " + M6_EYE, None)


M6_EYE = ("regions: E* = {hd-ld, ld-hd, ld-ld} (three solutions), D* = favoured hd-ld (our ld-hd: species 2 "
          "HD), C* = favoured ld-ld, B* = ld-mc, A* = mc-mc; by eye our boundaries lie on the scanned "
          "lines within one line width")


def test_M7():
    items = []
    for a, bc, e in MF.AHR_TABLE1:
        hl, pf = ms1_value("hl", a), ms1_value("pitchfork", a)
        items.append(f"alpha {a}: beta_crit {bc} +- {e}; MF beta_HL {hl:.5f} ({hl - bc:+.4f}), pitchfork "
                     f"{pf:.5f} ({pf - bc:+.4f})")
    report("M7", "report", "[AHR] Table I beta_crit(alpha) (exact / Monte Carlo) vs mean-field beta_HL(alpha) "
           "and pitchfork beta_sym(alpha)", "-", "; ".join(items), None)


def test_M12():
    rows = cached("b1", MF.beta1_line)
    dm = [abs(q["J_mf"] - 0.25) for q in rows]
    de = [abs(q["J_ex"] - 0.25) for q in rows]
    Ns = np.log([q["N"] for q in rows])
    report("M12", "conv", "beta = 1 line (alpha = delta = 1): lattice MF J(N) and exact (N+1)/(2(2N+1)) -> 1/4, "
           "N = 50, 100, 200, 400", "|J - 1/4| decreasing for both",
           f"MF: {', '.join(f'{d:.2e}' for d in dm)} (log-log slope {np.polyfit(Ns, np.log(dm), 1)[0]:.3f}); "
           f"exact: {', '.join(f'{d:.2e}' for d in de)} (slope {np.polyfit(Ns, np.log(de), 1)[0]:.3f})",
           all(np.diff(dm) < 0) and all(np.diff(de) < 0))
    report("M12", "report", "beta = 1 line: relative deviation MF vs exact and KMC R6 ((J1+J2)/2, VL1) vs exact", "-",
           "; ".join(f"N = {q['N']}: (MF - exact)/exact {(q['J_mf'] - q['J_ex']) / q['J_ex']:+.3e}, KMC - exact "
                     f"{q['J_kmc'] - q['J_ex']:+.1e} +- {q['J_kmc_err']:.1e}" for q in rows), None)


M16_REF = {3: "0.17082", 4: "0.25634", 5: "0.29776", 6: "0.31772", 8: "0.33079", 10: "0.33297",
           20: "0.33333", 50: "0.33333", 100: "0.33333"}


def test_M16():
    ms3 = cached("ms3", MF.read_ms3)
    get = lambda N, k: ms3[(N, k)][0]
    report("M16", "xcheck", "N = 2: no zero crossing of the real CP-odd eigenvalue in [0.05, 0.40] (prototype)",
           "none", "none" if get(2, "sym") is None else f"{get(2, 'sym')['beta']:.6f}", get(2, "sym") is None)
    for N, ref in M16_REF.items():
        v = get(N, "sym")["beta"]
        report("M16", "xcheck", f"beta_sym({N}) (real CP-odd eigenvalue = 0) vs prototype (max Re over all "
               f"eigenvalues; tolerance 1e-4 per [MF] M16)", f"{ref} within 1e-4", f"{v:.8f} (diff {v - float(ref):+.1e})",
               abs(v - float(ref)) <= 1e-4)
    same = all((ms3[(N, "maxre")][0] is None and get(N, "sym") is None) or
               (ms3[(N, "maxre")][0] is not None and get(N, "sym") is not None
                and abs(ms3[(N, "maxre")][0]["beta"] - get(N, "sym")["beta"]) < 1e-9) for N in MF.MS3_NS)
    report("M16", "report", "prototype definition (zero of max Re over all eigenvalues) vs ours (real CP-odd mode)",
           "-", "identical crossing at every N (the pitchfork mode is the last to cross at beta = 1/3; the complex "
           "pair restabilises below it)" if same else "differs: see MS3 file", None)
    v = get(400, "sym")["beta"]
    report("M16", "exact", "|beta_sym(400) - 1/3|", "< 1e-5", f"{abs(v - 1 / 3):.1e}", abs(v - 1 / 3) < 1e-5)
    report("M16", "report", "beta_sym(N) table (MS3)", "-",
           ", ".join(f"{N}: {'none' if get(N, 'sym') is None else format(get(N, 'sym')['beta'], '.8f')}"
                     for N in MF.MS3_NS), None)
    report("M16", "report", "beta_osc(N): zero crossing of the leading complex pair (unstable below), with its "
           "CP parity and period 2 pi/Im at the crossing", "-",
           ", ".join(f"{N}: none" if get(N, "osc") is None else
                     f"{N}: {get(N, 'osc')['beta']:.6f} ({get(N, 'osc')['parity']}, period "
                     f"{get(N, 'osc')['period']:.1f} = {get(N, 'osc')['period'] / N:.3f} N)" for N in MF.MS3_NS), None)
    te6 = MF.read_te6()
    small = [N for N in MF.MS3_NS if get(N, "sym") is not None and get(N, "sym")["beta"] > 0.275]
    report("M16", "report", "comparison with the exact finite-N loci (TE6 Binder crossings, delta = 1) and 0.275",
           "-", "exact: " + ", ".join(f"{p}: {b:.4f}" for p, b in te6) + f"; MF: beta_sym(6) = "
           f"{get(6, 'sym')['beta']:.4f}, beta_sym(8) = {get(8, 'sym')['beta']:.4f}; smallest N with beta_sym > "
           f"0.275: {min(small)}; MF lies above the exact loci at every common N", None)


def m17_statement(q):
    """Say from the data whether the profile difference at fixed d changes with N."""
    Ns = np.array([r["N"] for r in q], float)
    sl = [np.polyfit(np.log(Ns), np.log([r["prof_d"][d] for r in q]), 1)[0] for d in (10, 20)]
    if max(abs(v) for v in sl) < 0.1:
        far = max(r["prof_d"][40] for r in q)
        return (f"at fixed d the difference does not change with N (log-log slopes {sl[0]:+.2f}, {sl[1]:+.2f} at "
                f"d = 10, 20): the continuum and lattice boundary layers differ at a fixed width in sites, while the "
                f"bulk agrees (d >= 40: {far:.1e})")
    return (f"the difference falls with N at fixed d (log-log slopes {sl[0]:+.2f}, {sl[1]:+.2f} at d = 10, 20): "
            f"here the continuum profile does converge to the lattice one")


def test_M17():
    rows = MF.read_ms4()
    for b, br in ((0.275, "hd-ld"), (0.40, "sym"), (2.0, "sym")):
        q = [r for r in rows if r["beta"] == b]
        Ns = np.array([r["N"] for r in q], float)
        dJ = np.array([r["dJ_max"] for r in q])
        if np.all(dJ <= 1e-14):
            ok, txt = True, "at round-off for every N (the LD and HD currents are fixed by the plateau)"
        else:
            sl = np.polyfit(np.log(Ns), np.log(dJ), 1)[0]
            ok, txt = bool(np.all(np.diff(dJ) < 0) and sl <= -1.0), f"log-log slope {sl:.2f}"
        report("M17", "conv", f"continuum BVP vs lattice, beta = {b} ({br}), N = 100 ... 800: |J_BVP - J_lat|",
               "decreasing as 1/N or faster", ", ".join(f"{d:.1e}" for d in dJ) + f"; {txt}", ok)
        tab = "; ".join(f"N = {r['N']}: " + ", ".join(f"d>={d} {r['prof_d'][d]:.1e}" for d in MF.MS4_DIST) for r in q)
        report("M17", "report", f"beta = {b}: max |rho_BVP - rho_lat| (both species) over the sites at distance >= d "
               "from the nearer boundary, d = 5, 10, 20, 40 (user decision 2026-12-16: not a convergence test)", "-",
               tab + "; " + m17_statement(q), None)


EFGM_READ = {0.333: {"p": 0.27, "m": 0.23, "h": 0.50}, 0.1: {"p": 0.90, "m": 0.05, "h": 0.05}}
# bulk values read by eye from the [EFGM] Fig. 4a / 5a crops (Ref Figures/EFGM_fig4a.png, EFGM_fig5a.png),
# reading uncertainty +- 0.01 (one marker radius)


def test_M18():
    pr = cached("efgm", MF.efgm_profiles)
    for b, fig in ((0.333, "4a (ld-ld)"), (0.1, "5a (hd-ld)")):
        q = pr[b]
        mid = {k: float(q[k][15]) for k in ("p", "m", "h")}
        d = max(abs(mid[k] - EFGM_READ[b][k]) for k in mid)
        report("M18", "report", f"[EFGM] Fig. {fig}, beta = {b}, N = 32: our MF bulk (site 16) vs the crop read by "
               "eye (+- 0.01); check figure Ref Figures/EFGM_fig45a_check.png", "sanity: |diff| <= 0.03",
               f"ours p {mid['p']:.4f}, m {mid['m']:.4f}, h {mid['h']:.4f} ({q['class']}); read "
               f"{EFGM_READ[b]['p']}, {EFGM_READ[b]['m']}, {EFGM_READ[b]['h']}; max |diff| {d:.3f}", d <= 0.03)


D1 = {4: (0.143171791569, 1.658273974923), 6: (0.148156268043, 2.401433699944), 8: (0.151080895760, 3.114500471772)}
D1_RHO6 = [0.313093666, 0.333499804, 0.362141254, 0.400101473, 0.453847437, 0.538750066]
D2 = {4: (0.136228052069, 0.092067580223, 2.814360179186, 0.676525755173),
      6: (0.140748375888, 0.087661832977, 4.385804223921, 0.834395158116),
      8: (0.142701073360, 0.085123080243, 5.999183488551, 0.984625821307)}
# [EX2] Part D tables D.1 and D.2 (exact, printed to 12 digits)


def test_M19():
    rows = {q["N"]: q for q in cached("small", MF.small_n_table)}
    worst = max(max(abs(rows[N]["J_ex"] - J), abs(rows[N]["n_ex"] - n)) for N, (J, n) in D1.items())
    worst = max(worst, float(np.max(np.abs(rows[6]["rho1_ex"] - D1_RHO6))))
    report("M19", "exact", "exact solver (folder 5, power iteration) vs [EX2] D.1 table (J, <n>, N = 4, 6, 8; "
           "rho1(i), N = 6)", "<= 1e-9", f"{worst:.1e}", worst <= 1e-9)
    q6, q4 = rows[6], rows[4]
    for what, ref, v in [("N = 4 symmetric (unique): J", "0.1657361484", q4["J_sym"]),
                         ("N = 4 symmetric: n", "1.5357416796", q4["n_sym"]),
                         ("N = 6 symmetric (unstable): J", "0.1688451380", q6["J_sym"]),
                         ("N = 6 symmetric: n", "2.0324523464", q6["n_sym"]),
                         ("N = 6 broken: J1", "0.1959084513", q6["J1"]), ("N = 6 broken: J2", "0.1315870426", q6["J2"]),
                         ("N = 6 broken: n1", "3.2400645825", q6["n1"]), ("N = 6 broken: n2", "1.3791206325", q6["n2"]),
                         ("N = 6 CP-symmetrised: J", "0.1637477470", q6["J_cp"]),
                         ("N = 6 CP-symmetrised: n", "2.3095926075", q6["n_cp"])]:
        report("M19", "xcheck", f"beta = 0.275, {what}", f"{ref} within 1e-6", f"{v:.10f} (diff {v - float(ref):+.1e})",
               abs(v - float(ref)) <= 1e-6)
    ref = [0.2408059, 0.2774484, 0.3339171, 0.3952280, 0.4667469, 0.5954464]
    d = float(np.max(np.abs(q6["rho1_cp"] - ref)))
    report("M19", "xcheck", "N = 6 CP-symmetrised rho1(i), i = 1 ... 6", "prototype within 1e-6",
           " ".join(f"{v:.7f}" for v in q6["rho1_cp"]) + f" (max diff {d:.1e})", d <= 1e-6)
    report("M19", "report", "error vs N at beta = 0.275: (MF - exact)/exact for J and <n>, symmetric / CP-symmetrised; "
           "N where a broken MF state exists", "-",
           "; ".join(f"N = {N}: J {(q['J_sym'] - q['J_ex']) / q['J_ex']:+.3f} / {(q['J_cp'] - q['J_ex']) / q['J_ex']:+.3f}, "
                     f"n {(q['n_sym'] - q['n_ex']) / q['n_ex']:+.3f} / {(q['n_cp'] - q['n_ex']) / q['n_ex']:+.3f}"
                     + (" (broken)" if q["broken"] else "") for N, q in rows.items()), None)
    report("M19", "report", "N = 6 rho1(i): exact vs CP-symmetrised MF", "-",
           " ".join(f"{a:.4f}/{b:.4f}" for a, b in zip(q6["rho1_ex"], q6["rho1_cp"])), None)


def test_M20():
    rows = {q["N"]: q for q in cached("d2", MF.d2_table)}
    worst = max(max(abs(rows[N][k] - v) for k, v in zip(("J1_ex", "J2_ex", "n1_ex", "n2_ex"), D2[N])) for N in D2)
    report("M20", "exact", "exact solver vs [EX2] D.2 table (N = 4, 6, 8)", "<= 1e-9", f"{worst:.1e}", worst <= 1e-9)
    q = rows[6]
    for k, ref in (("J1", "0.1443589283"), ("J2", "0.0833356532"), ("n1", "4.6903620149"), ("n2", "0.6981529708")):
        report("M20", "xcheck", f"D.2 rates (0.175, 0.375), N = 6, species-1-dominant MF: {k}", f"{ref} within 1e-6",
               f"{q[k]:.10f} (diff {q[k] - float(ref):+.1e})", abs(q[k] - float(ref)) <= 1e-6)
    report("M20", "report", "D.2 rates: (MF - exact)/exact for J1, J2, n1, n2", "-",
           "; ".join(f"N = {N}: " + ", ".join(f"{k} {(q[k] - q[k + '_ex']) / q[k + '_ex']:+.3f}"
                                              for k in ("J1", "J2", "n1", "n2")) for N, q in rows.items()), None)


def read_f8():
    out = {}
    with open(os.path.join(MF.STAGE5, "data", "F8_logP0P1_scan.csv")) as f:
        for line in f:
            if line.startswith("#") or line.startswith("N,"):
                continue
            N, b, v = line.strip().split(",")
            if abs(float(b) - 0.275) < 1e-12:
                out[int(N)] = float(v)
    return out


def test_M21():
    ms3 = cached("ms3", MF.read_ms3)
    Nb = min(N for N in MF.MS3_NS if ms3[(N, "sym")][0] is not None and ms3[(N, "sym")][0]["beta"] > 0.275)
    f8 = read_f8()
    report("M21", "report", "smallest N with MF bistability at 0.275 vs the exact [AHR] order parameter "
           "ln[P(0)/P(1)] ([EX2] F.2, F8 file)", "MF breaks from N = 5; exact > 0 for all N <= 12",
           f"MF: from N = {Nb} (beta_sym(4) = {ms3[(4, 'sym')][0]['beta']:.4f} < 0.275 < beta_sym(5) = "
           f"{ms3[(5, 'sym')][0]['beta']:.4f}); exact ln[P(0)/P(1)]: "
           + ", ".join(f"N = {N}: {v:+.3f}" for N, v in sorted(f8.items()))
           + "; > 0 at every even N (single well, symmetric); the odd-N values are negative because of the "
             "parity effect of [EX2] F.2 point 3 (the d = 0 bin is starved), not a broken phase", None)


def test_M22():
    rows = [q for q in cached("static", MF.static_vs_kmc) if q["kind"] == "DR7"]
    band = {"J1": 0.05, "J2": 0.20, "n1": 0.10, "n2": 0.35}
    for q in rows:
        items, ok = [], True
        for k, b in band.items():
            mf, (km, eb, es) = q["mf"][k], q["kmc"][k]
            rel = (mf - km) / km
            ok &= abs(rel) <= b
            items.append(f"{k} MF {mf / (200 if k[0] == 'n' else 1):.5f} vs KMC {km / (200 if k[0] == 'n' else 1):.5f} "
                         f"+- {max(eb, es) / (200 if k[0] == 'n' else 1):.5f} ({rel:+.2%})")
        report("M22", "report", f"DR7 static ({q['b1']}, {q['b2']}), N = 200: MF species-1-dominant (raw, "
               f"{q['stable']}) vs KMC (5 seeds); n as n/N", "sanity: J1 5 %, J2 20 %, n1 10 %, n2 35 %",
               "; ".join(items), bool(ok))


def test_M23():
    rows = [q for q in cached("static", MF.static_vs_kmc) if q["kind"] == "R1"]
    for q in rows:
        k = q["kmc"]
        o = q["mf"]
        report("M23", "report", f"R1 ({q['b1']}, {q['b2']}), N = 200: J1 + J2, <n1 + n2>/N, <|n1 - n2|>/N; MF raw = "
               "CP-symmetrised (all three are CP-invariant)", "-",
               f"J1+J2 MF {o['J1'] + o['J2']:.5f} vs KMC {k['J_sum'][0]:.5f} +- {err(k['J_sum']):.5f}; n1+n2 MF "
               f"{(o['n1'] + o['n2']) / 200:.4f} vs {k['n_sum'][0] / 200:.4f} +- {err(k['n_sum']) / 200:.4f}; |n1-n2| MF "
               f"{abs(o['n1'] - o['n2']) / 200:.4f} vs {k['abs_dn'][0] / 200:.4f} +- {err(k['abs_dn']) / 200:.4f}", None)
    report("M23", "report", "phase at the R1 points", "-",
           "MF is in its broken (hd-ld) phase at 0.265, 0.275 and 0.285 (all < beta_HL = 0.32896); the KMC "
           "state is broken at 0.265 and symmetric at 0.285 > beta_crit = 0.275 ([AHR] Table I; [YY] Fig. 1, "
           "stage 8 TL1)", None)


def err(t):
    """Quoted KMC error: the larger of the block and the seed-scatter estimates."""
    return max(t[1], t[2])


def test_M24():
    pl = MF.tl2_plateaus()
    cf = MF.pick_branch(MF.closed_form(1, 1, 0.2675, 0.2675), "hd-ld")
    xcheck("M24", "alpha1* at beta = 0.2675 (closed form, hd-ld)", "0.29819", cf["a1s"])
    (rm, em), (rp, ep) = pl["rho_minus"], pl["rho_plus"]
    report("M24", "report", "TL2 plateaus (N = 100, beta = 0.2675, [L2S] L13: sites 11-25 / 76-90, n1 = 45-60): "
           "rho_- vs alpha1* and vs beta, rho_+ vs 1 - beta", "-",
           f"rho_- = {rm:.6f} +- {em:.6f}: - alpha1* = {rm - cf['a1s']:+.4f} ({(rm - cf['a1s']) / em:+.1f} sigma), "
           f"- beta = {rm - 0.2675:+.4f} ({(rm - 0.2675) / em:+.0f} sigma); rho_+ = {rp:.6f} +- {ep:.6f}: - (1 - beta) "
           f"= {rp - 0.7325:+.4f} ({(rp - 0.7325) / ep:+.0f} sigma); rho_- is {abs(rm - 0.2675) / abs(rm - cf['a1s']):.0f} "
           "times closer to alpha1* than to beta: the low plateau is the effective entry rate alpha1* (species 2 "
           "blocks the entrance), not beta; the remaining offsets are outside the MF approximation", None)


def test_M25():
    rows = cached("m25", MF.m25_table)
    for sys_, sec, what in (("alpha2_0", "J", "alpha2 = 0, beta1 = 0.275: J"),
                            ("alpha2_0", "rho1", "alpha2 = 0, N = 200: rho1(i), 200 sites"),
                            ("beta1", "J", "beta = 1 line: J1, J2")):
        q = [r for r in rows if r["system"] == sys_ and r["section"] == sec]
        dm = max(abs(r["mf"] - r["exact"]) for r in q)
        dk = max(abs(r["kmc"] - r["exact"]) / max(r["err_blocks"], r["err_seeds"] or 0) for r in q
                 if max(r["err_blocks"], r["err_seeds"] or 0) > 0)
        report("M25", "report", f"VL1 with a mean-field column, {what}", "-",
               f"max |MF - exact| {dm:.2e}; max |KMC - exact|/err {dk:.1f}; "
               + ("; ".join(f"N = {r['N']} {r['quantity']}: MF {r['mf']:.6f}, exact {r['exact']:.6f}, KMC {r['kmc']:.6f}"
                            for r in q) if sec == "J" else "rows in data/VM1_static_convergence.csv [m25]"), None)


def test_M26():
    q = cached("dwt", MF.dwt_leg_test)
    rm, rp = q["kmc_rho"]
    report("M26", "report", "DWT stationary test, R2 (N = 100, beta = 0.2675, 5 seeds): slope of ln P(x_s) on the "
           "leg (n1 = 45 ... 60, x_s from the TL2 plateaus) vs the DWT slope V/D, D = (J_L+J_R)/(2 (rho_R-rho_L)) "
           "([SH] Part B; [MF] A.4 corrected 2026-12-16)", "-",
           f"KMC slope {q['slope']:+.4f} +- {q['slope_err']:.4f} (seeds: {', '.join(f'{v:+.4f}' for v in q['slopes'])}); "
           f"DWT with MF rates (rho_L = alpha1* = {q['rho_L']:.5f}, rho_R = 1 - beta): V = {q['V']:+.5f}, "
           f"D = {q['D']:.4f}, V/D = {q['V'] / q['D']:+.4f} (= walker ln(J_R/J_L) = {q['ln_JR_JL']:+.4f}); "
           f"DWT with the measured TL2 plateaus (rho_- = {rm:.4f}, rho_+ = {rp:.4f}): V = {q['V_kmc']:+.5f}, "
           f"D = {q['D_kmc']:.4f}, V/D = {q['slope_kmc_plateaus']:+.4f} +- {q['slope_kmc_plateaus_err']:.4f}; "
           f"KMC / DWT(MF rates) = {q['slope'] / (q['V'] / q['D']):.3f}, KMC / DWT(TL2) = "
           f"{q['slope'] / q['slope_kmc_plateaus']:.3f}. Physics finding (hypothesis): near the finite-size "
           f"transition the KMC wall has almost no net drift: {q['V'] / q['D'] / q['slope']:.0f} times less than DWT with "
           f"MF rates and {q['slope_kmc_plateaus'] / q['slope']:.0f} times less than DWT with the measured plateaus", None)


# =============================================================================
# E.6 domain-wall theory
# =============================================================================

def test_M40():
    rng = np.random.default_rng(40)
    worst = 0.0
    for _ in range(2000):
        rl, rr = rng.uniform(0, 1, 2)
        if abs(rr - rl) < 0.05:
            continue
        worst = max(worst, abs(MF.dwt_velocity(rl, rr) - (1 - rl - rr)))
    w2 = 0.0
    for b1, b2 in ((0.275, 0.275), (0.2675, 0.2675), (0.375, 0.175), (0.325, 0.225), (0.175, 0.375)):
        s = MF.pick_branch(MF.closed_form(1, 1, b1, b2), "hd-ld")
        w2 = max(w2, abs(MF.dwt_velocity(s["a1s"], 1 - b1) - (b1 - s["a1s"])))
    report("M40", "exact", "V = (J_R - J_L)/(rho_R - rho_L) = 1 - rho_L - rho_R (random, |drho| >= 0.05)",
           "<= 1e-14", f"{worst:.1e}", worst <= 1e-14)
    report("M40", "exact", "V = beta1 - alpha1* for rho_L = alpha1*, rho_R = 1 - beta1 (hd-ld, 5 rate sets)",
           "<= 1e-14", f"{w2:.1e}", w2 <= 1e-14)
    for (b1, b2), ref, what in (((0.375, 0.175), "0.1764588811", "after the switch, Delta beta = 0.1"),
                                ((0.325, 0.225), "0.0730934671", "after the switch, Delta beta = 0.05"),
                                ((0.2675, 0.2675), "-0.03069", "hd-ld at beta = 0.2675")):
        s = MF.pick_branch(MF.closed_form(1, 1, b1, b2), "hd-ld")
        xcheck("M40", f"V = beta1 - alpha1*, {what}", ref, MF.dwt_velocity(s["a1s"], 1 - b1))


# =============================================================================
# E.7 bookkeeping
# =============================================================================

COPY_RE = re.compile(r'^# BEGIN COPY from "((?:8\) Two Species Large N|9\) Two Species Large N Driven)/[^"]+)" v(\S+), '
                     r'function (\S+); do not edit here$')


def source_block(text, name):
    """Top-level def/class/assignment `name`, verbatim, up to the next top-level line, trailing
    blank lines dropped."""
    lines = text.split("\n")
    starts = (f"def {name}(", f"class {name}:", f"class {name}(", f"{name} = ")
    for k, s in enumerate(lines):
        if s.startswith(starts):
            out = [s]
            for t in lines[k + 1:]:
                if t[:1] not in ("", " ", "\t"):
                    break
                out.append(t)
            while out and out[-1] == "":
                out.pop()
            return "\n".join(out) + "\n"
    return None


def copied_blocks(path):
    """[(source file, version, name, text)] of every BEGIN COPY ... END COPY block."""
    with open(path, encoding="utf-8") as f:
        lines = f.read().split("\n")
    out, k = [], 0
    while k < len(lines):
        m = COPY_RE.match(lines[k])
        if m:
            j = lines.index("# END COPY", k)
            out.append((m.group(1), m.group(2), m.group(3), "\n".join(lines[k + 1:j]) + "\n"))
            k = j
        k += 1
    return out


def stage8(src):
    """Source text and VERSION of a copied block; src = '<stage folder>/<file>' (stage 8 or 9, read in place)."""
    with open(os.path.join(MF.HERE, "..", src), encoding="utf-8") as f:
        text = f.read()
    return text, re.search(r'^VERSION = "([^"]+)"', text, re.M).group(1)


def test_M45():
    expected = {"meanfield.py": 14, "fig_meanfield.py": 7}
    for f, n_exp in expected.items():
        blocks = copied_blocks(os.path.join(HERE, f))
        bad = [n for src, ver, n, text in blocks
               if source_block(stage8(src)[0], n) != text or stage8(src)[1] != ver]
        report("M45", "exact", f"{f}: every BEGIN COPY ... END COPY block = its stage-8 or stage-9 source "
               f"(and the marker version = the source VERSION)", f"{n_exp} of {n_exp} identical",
               f"{len(blocks) - len(bad)} of {len(blocks)} identical" + (f"; differing: {', '.join(bad)}" if bad else ""),
               len(blocks) == n_exp and not bad)
    src, ver, n, text = copied_blocks(os.path.join(HERE, "meanfield.py"))[0]
    altered = text.replace("e", "E", 1)
    det = source_block(stage8(src)[0], n) != altered
    report("M45", "exact", "sensitivity: one character changed in a copied block is detected", "detected",
           "detected" if det else "NOT detected", det)


# =============================================================================

# =============================================================================
# E.5 time-dependent mean field (step 3)
# =============================================================================

def md(fam, N, dbeta, tau, ic, beta0=0.275):
    return MF.read_md(MF.md_path(fam, N, dbeta, beta0, tau, ic))


def fam_files(fam):
    import glob
    return sorted(glob.glob(os.path.join(MF.DATA, f"{fam}_N*_tau*_[LS].csv")))


def test_M27():
    path = os.path.join(MF.DATA, "MD0_N50_db0.1_b00.275_tau100_rk4order.csv")
    with open(path) as f:
        lines = [ln for ln in f if not ln.startswith("#")]
    a = np.genfromtxt(lines, delimiter=",", names=True)
    (sl, _), cov = np.polyfit(np.log(a["dt"]), np.log(a["err_n1"]), 1, cov=True)
    se = math.sqrt(cov[0, 0])
    e01 = float(a["err_n1"][a["k"] == 10][0])
    report("M27", "conv", "RK4 order: max error of n1(t_i) over one period vs DOP853 (rtol 1e-12, atol 1e-14, piecewise), "
           "N = 50, tau = 100, dbeta = 0.1, from the static hd-ld state; k = 3, 5, 10, 20, 40 (dt = 0.333 ... 0.025); "
           "switch-alignment assertion active", "fitted order 4.0 +- 0.3",
           f"order {sl:.3f} +- {se:.3f} (errors " + ", ".join(f"{v:.2e}" for v in a["err_n1"]) + ")", abs(sl - 4) <= 0.3)
    report("M27", "xcheck", "RK4 order vs prototype", "4.12 (prototype; tolerance 0.3, as the conv row)",
           f"{sl:.3f} (diff {sl - 4.12:+.3f})", abs(sl - 4.12) <= 0.3)
    report("M27", "conv", "max error of n1(t_i) at dt = 0.1 (the production step)", "<= 1e-7 particles",
           f"{e01:.2e} (n2: {float(a['err_n2'][a['k'] == 10][0]):.2e}, x(tau): {float(a['err_x_end'][a['k'] == 10][0]):.2e})",
           e01 <= 1e-7)
    report("M27", "xcheck", "max error of n1(t_i) at dt = 0.1 vs prototype", "3.2e-8 (prototype, +-0.05e-8)",
           f"{e01:.3e} (diff {e01 - 3.2e-8:+.1e})", abs(e01 - 3.2e-8) <= 0.05e-8)


def test_M28():
    for tau in (1.0, 10.0, 100.0):
        d = md("MD0", 1, 0.1, tau, "L")
        e1, e2 = MF.exact_floquet_N1(tau)
        dev = lambda n1, n2: max(np.max(np.abs(n1 - e1)), np.max(np.abs(n2 - e2)))
        diff = dev(d["phase"]["n1"], d["phase"]["n2"])
        o1 = MF.orbit_N1(d["x0"], tau, MF.DT_MAX)
        o2 = MF.orbit_N1(d["x0"], tau, 0.001)
        report("M28", "exact", f"N = 1 driven, tau = {tau:g}: MF periodic state vs exact Floquet state (dense expm of "
               "the 3 x 3 generators), max over the 100 phase points and both species; RK4 with dt_max = 0.001 "
               "(to separate the equations from the RK4 truncation error) and the orbit iterated to a residual < 1e-15",
               "<= 1e-10", f"{dev(o2['n1'], o2['n2']):.1e}", dev(o2["n1"], o2["n2"]) <= 1e-10)
        report("M28", "report", f"N = 1, tau = {tau:g}: the same at the production step dt = tau/(100 k) <= {MF.DT_MAX} "
               f"(k = {MF.phase_steps(tau)[0]}): RK4 truncation error (M27)", "-",
               f"{dev(o1['n1'], o1['n2']):.1e} (orbit iterated to < 1e-15); the MD0 run file, stopped by C.2 at "
               f"residual {d['summary']['res1']:.1e}: {diff:.1e}", None)


def driven_orbits(fams=("MD0",)):
    out = []
    for fam in fams:
        for f in fam_files(fam):
            d = MF.read_md(f)
            out.append((os.path.basename(f), d))
    return out


M29_FAMS = ("MD0", "MD1", "MD2", "MD3", "MD4", "MD5", "MD8")


def m29_backfill():
    """dn1, dn2, residuals and the Kahan-summed flux integrals (user, STOP 4) of every driven run file:
    data/M29_identity.csv."""
    path = os.path.join(MF.DATA, "M29_identity.csv")
    if not os.path.exists(path):
        return {}
    with open(path) as f:
        lines = [ln.rstrip("\n").split(",") for ln in f if not ln.startswith(("#", "file"))]
    return {v[0]: (float(v[2]), float(v[3]), float(v[4]), float(v[5]),
                   {k: float(x) for k, x in zip(("int_J1_in", "int_J1_out", "int_J2_in", "int_J2_out"), v[6:10])})
            for v in lines}


def test_M29():
    back = m29_backfill()
    for fam in M29_FAMS:
        orbs = [(n, d) for n, d in driven_orbits((fam,)) if d["summary"]["status"] == "period-tau"]
        if not orbs:
            if fam in ("MD0", "MD1", "MD2"):
                report("M29", "exact", f"{fam}: periodic orbits", "-", "no run files", False)
            continue
        r1 = max(d["summary"]["res1"] for _, d in orbs)
        ident, ratio, same, missing = [], [], [], 0
        for n, d in orbs:
            s = d["summary"]
            if n in back:                                  # Kahan-summed integrals (user, STOP 4)
                dn, I = back[n][:2], back[n][4]
                same.append(back[n][2] == back[n][3])
            else:
                missing += 1
                continue
            n1, n2 = d["phase"]["n1"][0], d["phase"]["n2"][0]
            ident.append(max(abs(dn[0] - (I["int_J1_in"] - I["int_J1_out"])) / n1,
                             abs(dn[1] - (I["int_J2_in"] - I["int_J2_out"])) / n2))
            ratio.append(max(abs(s["int_J1_in"] - s["int_J1_out"]) / s["int_J1_in"],
                             abs(s["int_J2_in"] - s["int_J2_out"]) / s["int_J2_in"]))
        report("M29", "exact", f"{fam}: {len(orbs)} period-tau orbits: stroboscopic residual", "< 1e-9",
               f"max residual {r1:.1e}", r1 < 1e-9)
        if missing or not ident:
            report("M29", "exact", f"{fam}: particle-balance identity", "all orbits", f"{missing} orbits without "
                   "n(end) - n(start) (run M29ID)", False)
            continue
        worst = orbs[int(np.argmax(ident))][0]
        report("M29", "exact", f"{fam}: particle-balance identity per species, n(tau) - n(0) = int_0^tau (J_in - J_out)"
               " dt, relative to the particle number (user, STOP 3); integrals Kahan-summed in the backfill (user, STOP 4)", "<= 1e-10",
               f"max {max(ident):.1e} ({len(ident)} orbits)" + (f"; recomputed residual = stored residual for "
               f"{sum(same)} of {len(same)} backfilled orbits" if same else ""),
               max(ident) <= 1e-10 and all(same))
        worst = orbs[int(np.argmax(ratio))][0]
        report("M29", "report", f"{fam}: |int (J_in - J_out) dt| / int J_in dt over one period (the former exact row, "
               "1e-8)", "-", f"max {max(ratio):.1e} ({worst}); this is the leftover non-periodicity of the orbit "
               "(residual < 1e-9 per site, summed over N sites) divided by int J_in dt, which is small at short tau; "
               "the identity row above shows the balance itself holds", None)


def m30_check(d, N, dbeta, tau):
    """Following: max_i ||x(t_i + tau/2) - S x(t_i)||; locked: periodicity of the mirror orbit S x(t + tau/2)."""
    k, _ = MF.phase_steps(tau)
    if d["summary"]["class"] == "following":
        out = MF.integrate_period(d["x0"], N, 0.275, dbeta, tau, k, keep_states=True)
        X = np.vstack((out["X"], out["x_end"][None, :]))
        h = MF.N_PHASE // 2
        return max(float(np.max(np.abs(X[i + h] - MF.cp_map(X[i])))) for i in range(h + 1))
    y0 = MF.cp_map(d["xhalf"])
    out = MF.integrate_period(y0, N, 0.275, dbeta, tau, k)
    return float(np.max(np.abs(out["x_end"] - y0)))


M30_CASES = [("MD0", N, 0.1, tau) for N, tau in ((1, 1.0), (1, 10.0), (1, 100.0), (6, 10.0), (6, 30.0), (6, 60.0),
                                                   (6, 120.0), (50, 100.0), (200, 0.5), (200, 1.0), (200, 2.0))]
M30_CASES += [("MD1", 200, 0.1, round(t * 200, 6)) for t in (5.0, 8.0)]
M30_CASES += [("MD2", 200, 0.05, round(t * 200, 6)) for t in (20.0, 40.0)]


def test_M30():
    rows = {"following": [], "locked": []}
    for fam, N, dbeta, tau in M30_CASES:
        p = MF.md_path(fam, N, dbeta, 0.275, tau, "L")
        if not os.path.exists(p):
            continue
        d = MF.read_md(p)
        if d["summary"]["status"] != "period-tau" or d["summary"]["class"] not in rows:
            continue
        rows[d["summary"]["class"]].append((f"{fam} N = {N} tau = {tau:g}", m30_check(d, N, dbeta, tau)))
    for cls, what in (("following", "following orbits: max over phase points of ||x(t + tau/2) - S x(t)||_inf"),
                      ("locked", "locked orbits: the mirror S x(t + tau/2), integrated one period from its own start, "
                                 "is periodic: ||y(tau) - y(0)||_inf")):
        q = rows[cls]
        worst = max(v for _, v in q) if q else np.nan
        report("M30", "exact", f"CP, {what} ({len(q)} orbits, IC L)", "<= 1e-7",
               "; ".join(f"{n}: {v:.1e}" for n, v in q), bool(q) and worst <= 1e-7)


def test_M31():
    N = 200
    xs, _, r = MF.state(N, 0.275, 0.275, "hd-ld")
    o = MF.observables(xs, N, r)
    q_static = (o["n1"] - o["n2"]) / N
    rows = []
    for tau in (2.0, 1.0, 0.5):
        d = md("MD0", N, 0.1, tau, "L")
        ph = d["phase"]
        amp = max(np.ptp(ph["n1"]), np.ptp(ph["n2"]))
        rows.append((tau, amp, d["summary"]["Q_over_N"]))
    amps = [v[1] for v in rows]
    dq = [abs(v[2] - q_static) for v in rows]
    ok = all(np.diff(amps) < 0) and all(np.diff(dq) < 0)
    report("M31", "conv", "tau -> 0, N = 200, dbeta = 0.1, IC L (tau = 2, 1, 0.5): orbit amplitude (peak-to-peak of "
           "n1, n2) -> 0 and Q/N -> the static hd-ld value", "both trends monotone",
           "; ".join(f"tau = {t:g}: amplitude {a:.4f}, Q/N {q:.6f}" for t, a, q in rows)
           + f"; static (n1 - n2)/N = {q_static:.6f}", ok)
    report("M31", "xcheck", "static hd-ld Q/N at beta0 = 0.275, N = 200 vs prototype (Part F corrected 2026-12-16: "
           "n1/N - n2/N of Part F; was 0.56893)", "0.568935543 (+-5e-9)",
           f"{q_static:.9f} (diff {q_static - 0.568935543:+.1e})", abs(q_static - 0.568935543) <= 5e-9)
    fp1, _, r1 = MF.broken_state(N, 0.175, 0.375)            # first-half rates, species 1 dominant
    fp2 = MF.cp_map(fp1)                                     # second-half rates: the mirror state
    rows = []
    for tau in (1e4, 2e4):
        d = md("MD0", N, 0.1, tau, "L")
        dh = max(abs(d["xhalf"][:N].sum() - fp1[:N].sum()), abs(d["xhalf"][N:].sum() - fp1[N:].sum()))
        de = max(abs(d["x0"][:N].sum() - fp2[:N].sum()), abs(d["x0"][N:].sum() - fp2[N:].sum()))
        rows.append((tau, dh, de, float(np.max(np.abs(d["xhalf"] - fp1)))))
    ok = rows[1][1] <= rows[0][1] + 1e-12 and rows[1][1] <= 1e-3 * N
    report("M31", "conv", "tau -> infinity, N = 200 (tau = 1e4, 2e4): end-of-half-period state x(tau/2) vs the static "
           "species-1-dominant fixed point of the first-half rates (0.175, 0.375); end of period vs its mirror",
           "trend monotone; |dn| at tau = 2e4 <= 1e-3 N",
           "; ".join(f"tau = {t:g}: max|dn| {a:.1e} (end of period {b:.1e}; ||dx||_inf {c:.1e})" for t, a, b, c in rows),
           ok)


M36_PROTO = {30.0: (1.748613, 2.342927, 2.941974, 2.305637), 120.0: (0.701173, 2.790135, 4.673914, 1.365288)}
M36_E4 = {30.0: (1.877466, 2.471777, 2.965601, 2.342728), 120.0: (1.010925, 3.257247, 4.113532, 1.591606)}


def test_M36():
    for tau in (10.0, 30.0, 60.0, 120.0):
        dL, dS = md("MD0", 6, 0.1, tau, "L"), md("MD0", 6, 0.1, tau, "S")
        ex = MF.X2.floquet(6, 0.275, 0.1, tau)
        idx = [0, 25, 50, 75]
        ours = dL["phase"]["n1_sym"][idx]
        exact = ex["n1"][idx]
        same = float(np.max(np.abs(dL["phase"]["n1"] - dS["phase"]["n1"])))
        report("M36", "report", f"N = 6 driven, tau = {tau:g}: symmetrised MF <n1> at t = 0, tau/4, tau/2, 3tau/4 vs "
               f"exact Floquet (folder 5 floquet); MF class {dL['summary']['class']} (IC S: {dS['summary']['class']}, "
               f"max |n1_L - n1_S| = {same:.1e})", "-",
               "MF " + ", ".join(f"{v:.6f}" for v in ours) + "; exact " + ", ".join(f"{v:.6f}" for v in exact)
               + "; MF - exact " + ", ".join(f"{v:+.4f}" for v in ours - exact), None)
        if tau in M36_PROTO:
            d = np.max(np.abs(ours - np.array(M36_PROTO[tau])))
            report("M36", "xcheck", f"N = 6, tau = {tau:g}: symmetrised MF <n1>(0, tau/4, tau/2, 3tau/4) vs prototype",
                   ", ".join(f"{v:.6f}" for v in M36_PROTO[tau]) + " (within 1e-5)",
                   ", ".join(f"{v:.6f}" for v in ours) + f" (max diff {d:.1e})", d <= 1e-5)
            d = np.max(np.abs(exact - np.array(M36_E4[tau])))
            report("M36", "exact", f"N = 6, tau = {tau:g}: our exact Floquet values vs the printed [EX2] E.4 values",
                   ", ".join(f"{v:.6f}" for v in M36_E4[tau]) + " (half a unit of the 6th decimal)",
                   ", ".join(f"{v:.6f}" for v in exact) + f" (max diff {d:.1e})", d <= 5e-7)


def md_family(fam):
    return cached(fam, lambda: MF.md_rows(fam))


M32_RANGE = {0.1: (5.70, 5.92), 0.05: (31.5, 33.6)}
M32_PROTO = {0.1: "5.75-5.875", 0.05: "32.0-33.1"}
M32_CLASS = [("MD1", 2.0, "locked", 0.538), ("MD1", 5.0, "locked", 0.500), ("MD1", 8.0, "following", None),
             ("MD1", 12.0, "following", None), ("MD2", 20.0, "locked", 0.32), ("MD2", 30.0, "locked", 0.10)]


def fmt_counts(rows):
    c = {}
    for r in rows:
        key = f"{r['status']} {r['class']}" if r["status"] == "period-tau" else f"{r['status']} (last {r['last_period_class']})"
        c[key] = c.get(key, 0) + 1
    return ", ".join(f"{k}: {v}" for k, v in sorted(c.items()))


def test_M32():
    for fam, db in (("MD1", 0.1), ("MD2", 0.05)):
        rows = md_family(fam)
        for ic in ("L", "S"):
            report("M32", "report", f"{fam} (dbeta = {db}), IC {ic}: orbit classification counts", "-",
                   fmt_counts([r for r in rows if r["ic"] == ic]), None)
        b = MF.tau_c_bracket(rows, "L")
        bt = MF.tau_c_bracket(rows, "L", tentative=True)
        bS = MF.tau_c_bracket(rows, "S")
        bf = MF.tau_c_bracket(rows, "L", which="first")
        lo, hi = M32_RANGE[db]
        txt = lambda q: ("none" if q is None else f"[{q[0]:g}, {q[1]:g}]" + (
            " (between: " + "; ".join(f"{t:g} {s} (last period {c})" for t, s, c in q[2]) + ")" if q[2] else ""))
        pb, pS = MF.proto_bracket(rows, "L"), MF.proto_bracket(rows, "S")
        ptxt = lambda q: "none" if q is None else f"[{q[0]:g}, {q[1]:g}]" + (
            " (unresolved: " + ", ".join(f"{t:g} {r}" for t, r in q[2]) + ")" if q[2] else "")
        ok = pb is not None and lo <= pb[0] and pb[1] <= hi
        report("M32", "xcheck", f"locking threshold tau_c/N, N = 200, dbeta = {db}, like with like (user, STOP 3): our "
               "orbits classified with the prototype's settings (converged if residual < 1e-7, locked if |Q|/N > 0.05); "
               "bracket (largest locked, first following above it), IC L", f"in [{lo}, {hi}] (prototype {M32_PROTO[db]})",
               f"{ptxt(pb)}; IC S: {ptxt(pS)}", ok)
        report("M32", "report", f"physics tau_c/N, dbeta = {db}: our settings (residual < 1e-9, locked if |Q|/N > 0.02), "
               "largest locked tau and the first following tau above it, IC L", "-",
               f"converged orbits {txt(b)}; with the last-period class of not-converged points {txt(bt)}; IC S {txt(bS)}"
               + ("; the not-converged points sit at the threshold and use up T_max = 2e5 time units: critical slowing "
                  "down" if b and b[2] else ""), None)
        if db == 0.05:
            for ic in ("L", "S"):
                f = MF.q_zero_fit(rows, ic)
                report("M32", "report", f"physics tau_c/N, dbeta = 0.05 (continuous: Q/N -> 0 smoothly), IC {ic}: "
                       "least-squares fit Q/N = c (tau_c - tau)^g (tau in units of N) to the converged points within 4 "
                       "of the zero", "-",
                       f"tau_c = {f['tau_c']:.3f} +- {f['tau_c_err']:.3f}, g = {f['g']:.3f} +- {f['g_err']:.3f}, "
                       f"c = {f['c']:.4f}; {len(f['points'])} points (tau/N {f['points'][0][0]:g} ... "
                       f"{f['points'][-1][0]:g}), rms residual {f['rms']:.1e}; linear extrapolation of the last two points: "
                       f"{f['z_lin']:.2f}; errors = least-squares covariance scaled by the misfit (mean field has no "
                       "noise)", None)
        report("M32", "report", f"dbeta = {db}: low-tau window (the literal C.4 reading: first following tau, last "
               "locked below it), IC L; listed apart from the main threshold", "-",
               txt(bf) + ("; a low-tau following window exists below the main threshold" if bf and b and bf[1] != b[1]
                          else "; same as the main threshold"), None)
    for fam, tN, cls, q in M32_CLASS:
        db = {"MD1": 0.1, "MD2": 0.05}[fam]
        r = [x for x in md_family(fam) if x["ic"] == "L" and abs(x["tN"] - tN) < 1e-9]
        if not r:
            report("M32", "xcheck", f"{fam} tau/N = {tN:g}: class", cls, "no run file", False)
            continue
        r = r[0]
        got = r["class"] if r["status"] == "period-tau" else f"{r['status']} (last period {r['last_period_class']})"
        if q is None:
            report("M32", "xcheck", f"dbeta = {db}, tau/N = {tN:g}, IC L: class vs prototype", cls, got, got == cls)
        else:
            tol = 5e-4 if q in (0.538, 0.500) else 5e-3
            ok = got == cls and abs(r["Q_over_N"] - q) <= tol
            report("M32", "xcheck", f"dbeta = {db}, tau/N = {tN:g}, IC L: class and Q/N vs prototype",
                   f"{cls}, Q/N = {q} (+-{tol:g})", f"{got}, Q/N = {r['Q_over_N']:.5f} (diff {r['Q_over_N'] - q:+.1e})", ok)
    for fam in ("MD1", "MD2"):
        co = MF.coexistence(md_family(fam))
        yes = [c for c in co if c[4]]
        report("M32", "report", f"{fam}: coexistence (IC L and IC S converge to different period-tau orbits, modulo "
               "the CP mirror; distance > 1e-6)", "-",
               f"{len(yes)} of {len(co)} taus with both converged" + (": " + "; ".join(
                   f"tau = {t:g} ({cL} / {cS}, distance {d:.2e})" for t, d, cL, cS, _ in yes) if yes else
                   f"; max distance {max((c[1] for c in co), default=np.nan):.1e}"), None)


M37_SAT = {0.1: 0.0675, 0.05: 0.0239}
M37_PROTO = {0.1: {8: 0.01154, 10: 0.02116, 15: 0.04321, 20: 0.06688, 30: 0.06753, 50: 0.06720},
             0.05: {20: 0.00204, 30: 0.01722, 40: 0.02394, 50: 0.02390}}
M37_PROTO_KMC_DIFF = {0.1: "+8 %", 0.05: "+6 %"}


def test_M37():
    kmc, _ = MF.td8()
    for fam, db in (("MD1", 0.1), ("MD2", 0.05)):
        rows = md_family(fam)
        tN, A = MF.mf_area_curve(rows)
        k = kmc[db]
        m = (k["tN"] >= tN.min()) & (k["tN"] <= tN.max())
        mf_at_k = np.interp(k["tN"][m], tN, A)
        d = mf_at_k - k["A"][m]
        sat = k["tN"][m] >= 25
        report("M37", "report", f"dbeta = {db}: MF one-lobe A/N^2 (IC L, period-tau orbits, linear interpolation in "
               f"tau/N) vs KMC TD8 at the {m.sum()} KMC points in the MF range", "-",
               f"rms difference: all {np.sqrt(np.mean(d ** 2)):.5f}, tau/N >= 25: {np.sqrt(np.mean(d[sat] ** 2)):.5f}; "
               f"mean (MF - KMC)/KMC for tau/N >= 25: {100 * np.mean(d[sat] / k['A'][m][sat]):+.1f} % "
               f"(prototype {M37_PROTO_KMC_DIFF[db]})", None)
        a50 = A[np.argmin(np.abs(tN - 50))]
        report("M37", "xcheck", f"dbeta = {db}: saturation A/N^2 (MF at tau/N = 50) vs prototype",
               f"{M37_SAT[db]} within 2 %", f"{a50:.5f} ({100 * (a50 / M37_SAT[db] - 1):+.2f} %)",
               abs(a50 / M37_SAT[db] - 1) <= 0.02)
        pts = []
        for t, v in M37_PROTO[db].items():
            j = np.where(np.abs(tN - t) < 1e-9)[0]
            pts.append(f"{t}: {v} vs {A[j[0]]:.5f}" if len(j) else f"{t}: {v} vs (no converged orbit)")
        report("M37", "report", f"dbeta = {db}: Part F prototype A/N^2 values vs ours (tau/N: prototype vs ours)", "-",
               "; ".join(pts), None)


def test_M38():
    loops, _ = MF.td7()
    rows = []
    for tau in sorted(loops):
        d = md("MD1", 200, 0.1, tau, "L")
        k = loops[tau]
        dist = np.sqrt(np.mean((d["phase"]["n1_sym"] - k["n1"]) ** 2 + (d["phase"]["n2_sym"] - k["n2"]) ** 2))
        cls = d["summary"]["class"] if d["summary"]["status"] == "period-tau" else d["summary"]["status"]
        rows.append(f"tau = {tau:g} ({cls}): {dist:.2f}")
    report("M38", "report", "loops vs KMC TD7 (dbeta = 0.1, N = 200): rms distance per phase point between the MF "
           "CP-symmetrised loop (IC L) and the KMC loop, sqrt(mean_i (dn1^2 + dn2^2)) in particles", "-",
           "; ".join(rows), None)


def test_M39():
    ons, _ = MF.d29_onsets()
    out = {}
    for fam, db in (("MD1", 0.1), ("MD2", 0.05)):
        rows = md_family(fam)
        b = MF.tau_c_bracket(rows, "L") or MF.tau_c_bracket(rows, "L", tentative=True)
        thr, lin, npt = MF.onset_rules(*MF.mf_area_curve(rows))
        V, tv = MF.drift_scale(db)
        o = ons[db]
        out[db] = {"tc": 0.5 * (b[0] + b[1]) if b else np.nan, "thr": o["threshold"], "lin": o["linear"][0],
                   "tv": tv, "mf_thr": thr, "mf_lin": lin}
        report("M39", "report", f"onsets, dbeta = {db} (tau/N)", "-",
               (f"MF tau_c in [{b[0]:g}, {b[1]:g}]" if b else "MF tau_c: no bracket")
               + f"; MF with the D29 rules: threshold {thr:g}, linear fit {lin:.2f} ({npt} points); KMC D29 one lobe: "
               f"threshold {o['threshold']:g}, linear fit {o['linear'][0]:g} +- {o['linear'][1]:g} (both lobes "
               f"{o['threshold_both']:g}, {o['linear_both'][0]:g} +- {o['linear_both'][1]:g}); drift 2/V = {tv:.2f} "
               f"(V = {V:.5f})", None)
    r = lambda k: out[0.05][k] / out[0.1][k]
    report("M39", "report", "amplitude dependence: ratio of each onset at dbeta = 0.05 to dbeta = 0.1", "-",
           f"KMC threshold rule {r('thr'):.2f}; KMC linear-fit rule {r('lin'):.2f}; drift scale 2/V {r('tv'):.2f}; "
           f"MF tau_c {r('tc'):.2f}; MF threshold rule {r('mf_thr'):.2f}; MF linear-fit rule {r('mf_lin'):.2f}", None)


# =============================================================================
# Step 4: M33-M35, M41-M44, M51 (MD8, user STOP 3)
# =============================================================================

def fl(x):
    try:
        return float(x)
    except (TypeError, ValueError):
        return np.nan


def tm7():
    return cached("TM7", lambda: MF.read_sections(os.path.join(MF.DATA, "TM7_speeds.csv")))


def test_M33():
    path = os.path.join(MF.DATA, "MD7_floquet.csv")
    if not os.path.exists(path):
        report("M33", "report", "Floquet multipliers (MD7)", "-", "not run", None)
        return
    with open(path) as f:
        head = "".join(ln for ln in f if ln.startswith("#"))
    root = re.search(r"tau_c from mu_1 = 1 \(brentq, xtol 1e-3\): (\S+);", head).group(1)
    rows = MF.read_sections(path)["main"]
    report("M33", "report", "N = 200, dbeta = 0.1: following orbit (Newton-Krylov on G = S Phi_(tau/2)) and its leading "
           "full-period multiplier mu_1 = lambda^2 of the CP-odd mode, against tau/N", "-",
           "; ".join(f"{fl(r['tau_over_N']):g}: mu_1 {fl(r['mu1']):.4f} (G residual {fl(r['residual']):.0e})" for r in rows),
           None)
    lead = [(fl(r["tau_over_N"]), r["lambda_2"], r["parity_2"]) for r in rows]
    report("M33", "report", "second multiplier of DG (lambda_2, parity) per tau/N", "-",
           "; ".join(f"{t:g}: {l} {p}" for t, l, p in lead), None)
    b = MF.tau_c_bracket(MF.md_rows("MD1"), "L")
    bs = MF.tau_c_bracket(MF.md_rows("MD1"), "S")
    m3 = MF.read_md3(200, 0.1, "L")
    m3s = MF.read_md3(200, 0.1, "S")
    txt = lambda q: "-" if q is None else f"[{q['lo']:g}, {q['hi']:g}]"
    report("M33", "report", "tau_c/N from mu_1(tau) = 1 (brentq) vs the C.4 brackets (M32 grid, MD3 bisection)", "-",
           f"mu_1 = 1 at {fl(root):.4f}; grid IC L [{b[0]:g}, {b[1]:g}], IC S [{bs[0]:g}, {bs[1]:g}]; bisection IC L "
           f"{txt(m3)}, IC S {txt(m3s)}", None)


def test_M34():
    for db in (0.1, 0.05):
        vals = []
        for N in MF.MD3_N:
            q = MF.read_md3(N, db, "L")
            if q is None:
                continue
            vals.append((N, q))
        if not vals:
            report("M34", "report", f"dbeta = {db}: tau_c/N vs N", "-", "MD3 not run", None)
            continue
        mid = [0.5 * (q["lo"] + q["hi"]) for _, q in vals]
        spread = (max(mid) - min(mid)) / np.mean(mid)
        report("M34", "report", f"dbeta = {db}: C.4 bisection bracket of tau_c/N (IC L; locked if |Q|/N > 0.02) vs N",
               "constant within 5 %? (report)",
               "; ".join(f"N = {N}: [{q['lo']:.4f}, {q['hi']:.4f}] (periods at the ends {q['periods'][0]}, "
                         f"{q['periods'][1]}" + (", tentative end" if any(q["tentative"]) else "") + ")" for N, q in vals)
               + f"; spread of the midpoints (max - min)/mean = {100 * spread:.1f} %"
               + ("; within 5 %" if spread <= 0.05 else "; NOT within 5 %"), None)
        if db == 0.05:
            fits = []
            for N in MF.MD3_N:
                rows = MF.md3_q_rows(N)
                if len([r for r in rows if r["status"] == "period-tau" and r["Q_over_N"] > MF.Q_FOLLOW]) >= 4:
                    f = MF.q_zero_fit(rows)
                    fits.append(f"N = {N}: tau_c = {f['tau_c']:.3f} +- {f['tau_c_err']:.3f}, g = {f['g']:.3f} +- "
                                f"{f['g_err']:.3f} ({len(f['points'])} points)")
            report("M34", "report", "dbeta = 0.05: Q -> 0 fit Q/N = c (tau_c - tau)^g per N (MD3 Q grid, tau/N 31.5 ... "
                   "35.5)", "-", "; ".join(fits) if fits else "not enough converged points", None)
    for ic in ("S",):
        for db in (0.1, 0.05):
            q, qL = MF.read_md3(200, db, ic), MF.read_md3(200, db, "L")
            if q and qL:
                report("M34", "report", f"dbeta = {db}, N = 200: bisection bracket IC S vs IC L", "-",
                       f"IC S [{q['lo']:.4f}, {q['hi']:.4f}], IC L [{qL['lo']:.4f}, {qL['hi']:.4f}]"
                       + ("; same" if abs(q["lo"] - qL["lo"]) < 1e-9 and abs(q["hi"] - qL["hi"]) < 1e-9 else
                          "; different (coexistence near tau_c)"), None)
    for N in MF.MD4_N:
        rows = MF.md_rows("MD4", N)
        if rows:
            tN, A = MF.mf_area_curve(rows)
            r = {round(t, 6): a for t, a in zip(tN, A)}
            report("M34", "report", f"MD4, N = {N}: one-lobe A/N^2 at tau/N = 10, 20, 50 (IC L, period-tau) and the grid "
                   "bracket of tau_c/N", "-",
                   ", ".join(f"{v:g}: {r.get(v, np.nan):.5f}" for v in (10, 20, 50))
                   + f"; bracket {MF.tau_c_bracket(rows, 'L')[:2] if MF.tau_c_bracket(rows, 'L') else '-'}", None)


def test_M35():
    for db in (0.1, 0.05):
        rows = MF.md5_rows(db)
        if not rows:
            report("M35", "report", f"beta0 = 0.331, dbeta = {db}", "-", "MD5 not run", None)
            continue
        for ic in ("L", "S"):
            report("M35", "report", f"beta0 = 0.331, dbeta = {db}, IC {ic}: orbit classification counts", "-",
                   fmt_counts([r for r in rows if r["ic"] == ic]), None)
        b = MF.tau_c_bracket(rows, "L")
        bt = MF.tau_c_bracket(rows, "L", tentative=True)
        bS = MF.tau_c_bracket(rows, "S")
        f = lambda q: "none" if q is None else f"[{q[0]:g}, {q[1]:g}]" + (f" ({len(q[2])} not-converged between)" if q[2] else "")
        tN, A = MF.mf_area_curve(rows)
        sat = A[-1] if len(A) else np.nan
        report("M35", "report", f"beta0 = 0.331, dbeta = {db}: tau_c/N (largest locked, first following above it) and "
               "A/N^2", "-", f"IC L {f(b)}; with last-period classes {f(bt)}; IC S {f(bS)}; A/N^2 at the largest tau/N "
               f"({tN[-1] if len(tN) else np.nan:g}): {sat:.5f}; at beta0 = 0.275: tau_c/N "
               f"{'5.7-6.1' if db == 0.1 else '35.1 (Q -> 0)'}", None)
        co = [c for c in MF.coexistence(rows) if c[4]]
        report("M35", "report", f"beta0 = 0.331, dbeta = {db}: coexistence of IC L and IC S orbits", "-",
               f"{len(co)} taus" + (": " + ", ".join(f"{t / 200:g}" for t, *_ in co) if co else ""), None)


def test_M41():
    d = tm7()["m41"]
    for r in d:
        rel = fl(r["rel_diff"])
        report("M41", "conv", f"one-species front (alpha2 = 0), N = 600, (alpha, beta) = ({r['case'][1:4]}, "
               f"{r['case'].split('_b')[1]}), step at site 300: lattice-MF front speed vs V = beta - alpha",
               "within 1 % after the transient",
               f"{fl(r['speed']):.7f} +- {fl(r['speed_err']):.1e} vs {fl(r['V']):+.4f} (rel {rel:+.1e}); window "
               f"t = {fl(r['t_lo']):g} ... {fl(r['t_hi']):g} (transient t < 200 skipped; front x = {fl(r['x_lo']):.1f} "
               f"... {fl(r['x_hi']):.1f})", abs(rel) <= 0.01)


def test_M42():
    d = tm7()["m42"]
    fr = MF.read_sections(os.path.join(MF.DATA, "MD6_fronts.csv"))["main"]
    for r in d:
        db = fl(r["dbeta"])
        q = [x for x in fr if x["run"] == f"M42_db{db:g}"]
        t = np.array([fl(x["t"]) for x in q])
        xf = np.array([fl(x["x_f"]) for x in q])
        m = np.isfinite(xf) & (xf >= 20) & (xf <= 180)
        t1, t2 = t[m][0], t[m][-1]
        h = 0.5 * (t1 + t2)
        s1 = np.polyfit(t[m & (t <= h)], xf[m & (t <= h)], 1)[0]
        s2 = np.polyfit(t[m & (t > h)], xf[m & (t > h)], 1)[0]
        first = t[np.isfinite(xf)][0]
        report("M42", "report", f"two species, N = 200, dbeta = {db:g}: species-1 front after the switch (start: static "
               "first-half state) vs the quasi-static V", "report speed, window and the transient",
               f"{fl(r['speed']):.4f} +- {fl(r['speed_err']):.4f} vs V = {fl(r['V']):.5f} (ratio "
               f"{fl(r['speed']) / fl(r['V']):.2f}); window t = {fl(r['t_lo']):g} ... {fl(r['t_hi']):g} (front 20 ... 180); "
               f"first and second half of the window {s1:.4f}, {s2:.4f}; transient: no front (g <= 0.05) before t = "
               f"{first:g}; the quasi-static DWT ignores the relaxation of species 2 after the switch", None)


def test_M43a():
    d = {fl(r["tau"]): r for r in tm7()["kmc_d30"]}
    ref = {2000.0: (0.206, 0.010), 5000.0: (0.278, 0.006)}
    for tau, (v, e) in ref.items():
        r = d.get(tau)
        got = (round(fl(r["speed_mean"]), 3), round(fl(r["speed_sem"]), 3)) if r else None
        report("M43a", "exact", f"copied stage-9 D30 estimator on the DR8 files, tau = {tau:g} (same code, same data)",
               f"{v:.3f} +- {e:.3f}", "no data" if r is None else
               f"{fl(r['speed_mean']):.5f} +- {fl(r['speed_sem']):.5f} ({r['n_crossings']} crossings, {r['n_files']} files)",
               got == (v, e))


def test_M43():
    d = tm7()
    kmc = {fl(r["tau"]): r for r in d["kmc_d30"]}
    front = {fl(r["dbeta"]): fl(r["speed"]) for r in d["m42"]}
    for r in d["m43"]:
        db, tau = fl(r["dbeta"]), fl(r["tau"])
        v = [float(x) for x in r["speeds"].split()]
        distinct = sorted(set(round(x, 6) for x in v))
        k = kmc.get(tau)
        report("M43", "report", f"apparent (D30) speed of the MF orbit, dbeta = {db:g}, tau = {tau:g} (MF {r['mf_class']}) "
               "vs the MF front speed (M42) and the KMC D30", "report both speeds",
               f"MF D30, distinct values over the {len(v)} half-period crossings of two periods: "
               f"{', '.join(f'{x:.4f}' for x in distinct)} (deterministic; the two half-periods differ; mean "
               f"{np.mean(v):.4f}); MF front speed {front[db]:.4f}"
               + (f"; KMC D30 {fl(k['speed_mean']):.3f} +- {fl(k['speed_sem']):.3f}" if k and db == 0.1 else ""), None)
    path = os.path.join(MF.DATA, "M43_prior_state.csv")
    if not os.path.exists(path):
        report("M43", "report", "front speed vs time since the switch and vs the prior state", "-", "not run", None)
        return
    p = MF.read_sections(path)
    for db in (0.1, 0.05):
        for N in ("200", "1000"):
            q = [r for r in p["local"] if fl(r["dbeta"]) == db and r["N"] == N and r["start"] == "static"]
            sel = q[::max(1, len(q) // 8)]
            report("M43", "report", f"dbeta = {db:g}, N = {N}, start = static first-half state: MF front speed against "
                   "the time since the switch (slope over 100-unit windows, front 20 sites from both ends)",
                   "transient or steady? (report)",
                   "; ".join(f"t {fl(r['t_center']):g} (x {fl(r['x_mean']):.0f}): {fl(r['speed']):.4f}" for r in sel)
                   + f"; last window {fl(q[-1]['speed']):.4f}", None)
    for r in p["summary"]:
        tr = np.array([fl(x["x_f"]) for x in p["track"] if x["dbeta"] == r["dbeta"] and x["start"] == r["start"]
                       and x["N"] == r["N"]])
        tr = tr[np.isfinite(tr)]
        span = float(tr.max() - tr.min()) if tr.size else 0.0
        if span < 20:
            report("M43", "report", f"dbeta = {fl(r['dbeta']):g}, N = {r['N']}: front after the switch from the prior "
                   f"state '{r['start']}' ({r['prior_class']}; n1, n2 at the switch {fl(r['n1_start']):.2f}, "
                   f"{fl(r['n2_start']):.2f})", "-", f"no travelling front: the species-1 front stays at x = "
                   f"{tr.min():.0f} ... {tr.max():.0f} and dissolves (no speed measurable)", None)
            continue
        report("M43", "report", f"dbeta = {fl(r['dbeta']):g}, N = {r['N']}: front after the switch from the prior state "
               f"'{r['start']}' ({r['prior_class']}; n1, n2 at the switch {fl(r['n1_start']):.2f}, {fl(r['n2_start']):.2f})",
               "-", f"first front (g > 0.05) at t = {fl(r['first_front_t']):g}; bulk-window speed {fl(r['speed']):.4f} +- "
               f"{fl(r['speed_err']):.4f} (t = {fl(r['t_lo']):g} ... {fl(r['t_hi']):g}; halves {fl(r['speed_first_half']):.4f}, "
               f"{fl(r['speed_second_half']):.4f}); quasi-static V {fl(r['V']):.4f}", None)
    for db in (0.1, 0.05):
        for tau in MF.M43_TAUS:
            for half in ("1", "2"):
                q = [r for r in p["orbit"] if fl(r["dbeta"]) == db and fl(r["tau"]) == tau and r["half"] == half]
                if not q:
                    report("M43", "report", f"orbit dbeta = {db:g}, tau = {tau:g}, half {half}", "-",
                           "no species-1 front in the bulk (20 ... 180) in this half-period", None)
                    continue
                vf = np.array([fl(r["front_speed"]) for r in q])
                rh = np.array([fl(r["rh_speed"]) for r in q])
                vd = np.array([fl(r["d30_speed"]) for r in q])
                ok = np.isfinite(rh)
                report("M43", "report", f"inside the converged orbit, dbeta = {db:g}, tau = {tau:g} ({q[0]['class']}), "
                       f"half {half}: true front speed, Rankine-Hugoniot 1 - rho_L - rho_R and the D30 speed "
                       "-dn1/dt/(rho+ - rho-) per 100-unit window with the front in the bulk", "-",
                       f"{len(q)} windows (t since switch {fl(q[0]['t_since_switch']):g} ... {fl(q[-1]['t_since_switch']):g}, "
                       f"x {fl(q[0]['x_mean']):.0f} -> {fl(q[-1]['x_mean']):.0f}); front {vf[0]:+.4f} -> {vf[-1]:+.4f}; "
                       f"max |front - RH| {np.max(np.abs(vf[ok] - rh[ok])) if ok.any() else np.nan:.4f}"
                       f" (last window {abs(vf[-1] - rh[-1]):.4f}); D30 {vd[0]:+.4f} -> {vd[-1]:+.4f}", None)
    st = {(fl(r["dbeta"]), r["start"]): r for r in p["summary"] if r["N"] == "200"}
    report("M43", "report", "hypothesis (user): the tau-dependence of D30 is physical (deeper prior state -> faster "
           "front), not an estimator artefact", "report what the numbers say",
           f"MF: the steady front speed does not depend on the prior state (dbeta = 0.1: static start "
           f"{fl(st[(0.1, 'static')]['speed']):.4f}, tau = 5000 start {fl(st[(0.1, 'tau5000')]['speed']):.4f}; dbeta = 0.05: "
           f"{fl(st[(0.05, 'static')]['speed']):.4f}, {fl(st[(0.05, 'tau2000')]['speed']):.4f}, "
           f"{fl(st[(0.05, 'tau5000')]['speed']):.4f}); it obeys 1 - rho_L - rho_R at every time and grows after the switch "
           "while the densities on both sides relax; D30 = -dn1/dt/(rho+ - rho-) also counts the bulk density "
           "relaxation and uses fixed densities, so it differs from the true front speed (see the orbit rows); at "
           "tau = 2000, dbeta = 0.1 the MF orbit has no front in the bulk. MF does not support 'deeper prior state -> "
           "faster front'; it cannot decide for the KMC, whose tau = 2000 orbit does carry a moving front", None)


def test_M44():
    rows = MF.m44_table()
    report("M44", "report", "kinematic velocities v_c = 1 - 2 rho and tau_kin = 2N/|v_c| (N = 200)", "table",
           "; ".join(f"{st} | species {sp} {side}: rho {rho:.4f}, v_c {v:+.4f}, tau_kin {tk:.0f} (tau_kin/N {tk / 200:.2f})"
                     for st, sp, side, rho, v, tk in rows), None)
    proto = {("beta0 = 0.275 hd-ld", 1, "LD side (alpha1*)"): 0.3952, ("beta0 = 0.275 hd-ld", 1, "HD"): -0.4500,
             ("beta0 = 0.275 hd-ld", 2, "LD"): 0.7029}
    for (st, sp, side), v0 in proto.items():
        v = [r[4] for r in rows if r[0] == st and r[1] == sp and r[2] == side][0]
        report("M44", "xcheck", f"kinematic velocity at beta0, species {sp} {side} vs Part F prototype",
               f"{v0} (+-5e-5)", f"{v:.6f} (diff {v - v0:+.1e})", abs(v - v0) <= 5e-5)


def test_M51():
    """MD8 (user, STOP 3): low-tau features vs N; hypothesis only."""
    letters, d26, _ = MF.kmc_extrema()
    feats = {}
    for N in MF.MD8_N:
        if not MF.md_rows("MD8", N):
            continue
        ft = MF.md8_features(N)
        feats[N] = ft
        for ic in ("L", "S"):
            g = ft[ic]
            report("M51", "report", f"MD8, N = {N}, IC {ic}: following windows on the tau/N grid (first ... last "
                   "following point; outer neighbours) and the Q/N dips of locked orbits", "-",
                   f"{g['n']} points; windows: " + ("; ".join(f"{w['first']:g} ... {w['last']:g} (neighbours "
                   f"{w['below']:g}, {w['above']:g})" for w in g["windows"]) or "none")
                   + "; dips: " + (", ".join(f"{m['tN']:g} (Q/N {m['Q']:.3f})" for m in g["minima"]) or "none")
                   + (f"; not converged: {', '.join(f'{t:g}' for t in g['not_converged'])}" if g["not_converged"] else ""),
                   None)
    if len(feats) >= 2:
        def lowest(ic, key):
            out = {}
            for N, ft in feats.items():
                w = [x for x in ft[ic]["windows"] if x["first"] > 1.0]
                out[N] = w[0][key] if w else np.nan
            return out
        lo, hi = lowest("L", "first"), lowest("L", "last")
        report("M51", "report", "scaling test: edges of the main low-tau following window (IC L, first window above "
               "tau/N = 1) vs N, against the KMC spread extrema (stage 9: D23 letters at N = 200; D26 minimum per N)",
               "hypothesis only; scaling holds if the edges agree within the grid step 0.05",
               "; ".join(f"N = {N}: {lo[N]:g} ... {hi[N]:g}" for N in feats)
               + f"; spread of the lower edge {np.nanmax(list(lo.values())) - np.nanmin(list(lo.values())):.2f}, upper "
               f"{np.nanmax(list(hi.values())) - np.nanmin(list(hi.values())):.2f}; KMC letters (N = 200): "
               + ", ".join(f"{k} {v[0]:.3f} +- {v[1]:.3f}" for k, v in sorted(letters.items()))
               + "; KMC D26 minimum tau/N: " + ", ".join(f"N = {N}: {v['min'][0]:.2f} +- {v['min'][1]:.2f}"
                                                        for N, v in sorted(d26.items())), None)
    if feats:
        txt = []
        for N, ft in feats.items():
            for ic in ("L", "S"):
                w = ft[ic]["windows"]
                main = [x for x in w if x["first"] > 1.0]
                if not main:
                    continue
                c1 = 0.5 * (main[0]["first"] + main[0]["last"])
                txt.append(f"N = {N} IC {ic}: centres " + ", ".join(
                    f"{0.5 * (x['first'] + x['last']):g} (x{c1 / (0.5 * (x['first'] + x['last'])):.2f})" for x in w))
        report("M51", "report", "following-window centres and the ratio (main-window centre)/(window centre); a "
               "sequence 1, 2, 3, 4 would mean windows at tau_1/k (subharmonic pattern; hypothesis only)", "-",
               "; ".join(txt), None)
    path = os.path.join(MF.DATA, "TM8_low_tau_Q.csv")
    if os.path.exists(path):
        osc = MF.read_sections(path).get("osc", [])
        report("M51", "report", "period of the oscillating (CP-even complex) mode of the symmetric state at beta0 vs N, "
               "and the feature positions in units of it (hypothesis only)", "-",
               "; ".join(f"N = {r['N']}: T_osc = {fl(r['T_osc']):.1f} = {fl(r['T_osc_over_N']):.3f} N "
                         f"(Re lambda {fl(r['lambda_re']):+.2e})" for r in osc)
               + "; letters as tau / T_osc (N = 200): " + ", ".join(
                   f"{k} {v[0] / fl(osc[1]['T_osc_over_N']):.3f}" for k, v in sorted(letters.items())), None)


M50_PARTH4 = {"MD3": ("10-20 min with the pool (estimate 60-70 min given at STOP 3+)", 20 * 60),
              "MD4": ("8-15 min with the pool", 15 * 60), "MD5": ("6-12 min with the pool", 12 * 60),
              "MD8": ("user rule: ask if > 1 h with the pool (estimate 20-35 min)", 30 * 60)}


M50_PARTH = {"MD0": ("2-5 min single process", 5 * 60), "MD1": ("8-15 min with the pool", 15 * 60),
             "MD2": ("12-20 min with the pool", 20 * 60)}


def test_M50():
    import re
    for fam, (est, upper) in {**M50_PARTH, **M50_PARTH4}.items():
        path = os.path.join(MF.DATA, f"{fam}_runtimes.csv")
        if not os.path.exists(path):
            report("M50", "exact", f"{fam}: run time logged", "logged", "no log", False)
            continue
        with open(path) as f:
            head = f.readline()
            rows = [ln.rstrip("\n").split(",") for ln in f if not ln.startswith("task")]
        m = re.search(r"wall ([\d.]+) s with (\d+) workers; CPU sum ([\d.]+) s", head)
        wall, wk, cpu = float(m.group(1)), int(m.group(2)), float(m.group(3))
        longest = max(rows, key=lambda r: float(r[1]))
        kind = "report" if fam == "MD3" else "exact"     # user, STOP 4: 60-70 min approved before the run
        report("M50", kind, f"{fam}: run time (wall, CPU, workers) against Part H ({est})",
               "logged; wall <= 2 x the upper estimate",
               f"{len(rows)} tasks, wall {wall / 60:.1f} min with {wk} workers, CPU {cpu / 60:.1f} min; longest task "
               f"{float(longest[1]):.0f} s ({longest[0]}, {longest[2]})"
               + ("; report row (user, STOP 4): the 60-70 min estimate was approved before the run" if fam == "MD3" else ""),
               None if fam == "MD3" else wall <= 2 * upper)
    nf = sum(len([r for r in MF.md5_rows(db) if r["ic"] == ic]) for db in (0.1, 0.05) for ic in "LS") - len(MF.md5_coarse_tasks())
    report("M50", "report", "MD5 fine grid (not in the log above, which covers the 24 coarse tasks only)", "-",
           f"{nf} of {4 * 30} fine tasks finished: 2 workers 20:05-21:15 beside MD3, then 14 workers 21:16-21:33; "
           "stopped early on purpose (user, 2026-12-16: secondary comparison, run-time limit; about 13 min per point "
           "near tau_c, 1.5 h more for the rest)", None)


STEP1 = ["M1", "M2", "M3", "M4", "M8", "M9", "M10", "M11", "M13", "M14", "M15", "M15_diag", "M40", "M45"]
STEP2 = ["M5", "M6", "M7", "M12", "M16", "M17", "M18", "M19", "M20", "M21", "M22", "M23", "M24", "M25", "M26"]
STEP3 = ["M27", "M28", "M29", "M30", "M31", "M32", "M36", "M37", "M38", "M39"]
STEP4 = ["M33", "M34", "M35", "M41", "M42", "M43a", "M43", "M44", "M51", "M50"]
ALL = STEP1 + STEP2 + STEP3 + STEP4


def write_report(times, total):
    import scipy
    os.makedirs(MF.DATA, exist_ok=True)
    n = {v: sum(1 for r in ROWS if r[5] == v) for v in ("pass", "FAIL", "report")}
    with open(REPORT, "w", encoding="utf-8", newline="\n") as f:
        f.write("# Test report, stage 11 (mean field), steps 1-4 of [MF] Part J\n\n")
        f.write(f"- program: test_meanfield.py with meanfield.py {MF.VERSION}; tasep2_exact.py "
                f"{MF.X2.VERSION}, tasep1_exact.py {MF.X1.VERSION} (imported read-only)\n")
        f.write(f"- date: {time.strftime('%Y-%m-%d %H:%M')}; Python {platform.python_version()}, NumPy "
                f"{np.__version__}, SciPy {scipy.__version__}; {platform.processor() or platform.machine()}, "
                f"{os.cpu_count()} logical CPUs, pool workers {MF.workers_default()}\n")
        f.write(f"- result: {n['pass']} pass, {n['FAIL']} FAIL, {n['report']} report; wall time {total:.1f} s\n")
        f.write("- run times (s): " + ", ".join(f"{k} {v:.1f}" for k, v in times.items()) + "\n\n")
        f.write("| test | kind | what | expected | measured | verdict |\n|---|---|---|---|---|---|\n")
        for r in ROWS:
            f.write("| " + " | ".join(str(c).replace("|", "/") for c in r) + " |\n")


def main(argv):
    names = [a for a in argv if a.startswith("M")] or ALL
    t0 = time.perf_counter()
    times = {}
    for name in names:
        t = time.perf_counter()
        globals()[f"test_{name}"]()
        times[name] = time.perf_counter() - t
    total = time.perf_counter() - t0
    print(f"{sum(r[5] == 'pass' for r in ROWS)} pass, {sum(r[5] == 'FAIL' for r in ROWS)} FAIL, "
          f"{sum(r[5] == 'report' for r in ROWS)} report; {total:.1f} s")
    print("times: " + ", ".join(f"{k} {v:.1f}" for k, v in times.items()))
    if names is ALL:
        write_report(times, total)
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
