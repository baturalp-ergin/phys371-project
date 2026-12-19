"""Validation tests B1-B18 for the two-species KMC tasep2 (KMC_2SPECIES.md, Part G).

Runs tasep2(.exe) (built by build.bat, which also runs B1 = mt_test) at the test points,
compares with the exact results of stage 5 (data/TE3_exact_P_N6_b0.275.csv,
data/E4_floquet_N6_db0.100.csv, the reference values of EXACT_2SPECIES.md Part D and the
solver '5) Two-Species TASEP Exact/tasep2_exact.py'), prints the test table and writes it to
data/test_report_kmc2.md.

  python test_kmc_2species.py              all tests
  python test_kmc_2species.py B4 B10       only these tests (S = scratch-build sensitivity,
                                           B18 = compact vs teaching version)
  python test_kmc_2species.py --reuse      reuse existing data/*.csv outputs

Run the full suite in the cloud or with a python.org install, not in Spyder's runtime
Python (project rules section 3: numpy.linalg LAPACK fault 0xc06d007f).

Pass rules (KMC_1SPECIES.md Part G, taken over by KMC_2SPECIES.md Part F):
  single number      |z| < 3, z = (KMC - exact) / sigma
  many independent   chi^2 inside the two-sided 99.73 % interval of chi^2_dof,
  numbers            dof = points - constraints, AND no point with |z| > Z_MAX
  profiles, p(n1,n2) Hotelling T^2 over B block vectors: (B - p) T^2 / [p (B - 1)] ~ F(p, B - p),
  phase curves       two-sided 99.73 % interval, AND no point beyond Z_MAX_BLOCK (sigma from
                     20 blocks: t(19) value 5.10) or 4 (sigma from >= 100 blocks)
  Block length for T^2: rule v2 of KMC_1SPECIES Part E (tau_int of the slow observables
  from 4096 micro-blocks, Sokal window c = 6, L = 10 tau_int), with the two slow observables
  n1 - n2 (the flip between the two lobes) and n1 + n2 (total number); the larger tau wins.
  The 729-state chi^2 of B4 is a diagnostic, the primary B4 gate is T^2 on p(n1, n2).
"""

import importlib.util
import math
import os
import re
import subprocess
import sys
import time
from concurrent.futures import ThreadPoolExecutor

import numpy as np
from scipy.stats import chi2
from scipy.stats import f as f_dist

HERE = os.path.dirname(os.path.abspath(__file__))
EXT = ".exe" if os.name == "nt" else ""
EXE = os.path.join(HERE, "tasep2" + EXT)
EXE_PLAIN = os.path.join(HERE, "tasep2_plain" + EXT)      # compact version, built by build.bat
MT_TEST = os.path.join(HERE, "mt_test" + EXT)
MT_DIR = os.path.join(HERE, "..", "Mersenne Twister")
DATA = os.path.join(HERE, "data")
EXACT_DIR = os.path.join(HERE, "..", "5) Two-Species TASEP Exact")
TE3_CSV = os.path.join(EXACT_DIR, "data", "TE3_exact_P_N6_b0.275.csv")
E4_CSV = os.path.join(EXACT_DIR, "data", "E4_floquet_N6_db0.100.csv")

P_LO, P_HI = 0.00135, 0.99865                               # two-sided 3-sigma interval
Z_MAX_BLOCK = 5.10      # outlier limit when sigma comes from 20 blocks: t(19) value with the
                        # two-sided tail of a Gaussian 4 sigma (6.33e-5)
Z_MAX = 4.0             # outlier limit when sigma comes from >= 100 blocks
M_MICRO = 4096          # micro-blocks written by --profile-blocks
SOKAL_C = 6.0           # Sokal window: smallest W with W >= c tau_int(W)
TAU_REL_MAX = 0.10      # accept tau_int only if sqrt(2(2W+1)/M) <= 10 %
L_OVER_TAU = 10.0       # block length L = 10 tau_int
FALLBACK_B = 200        # target number of blocks when tau_int is not accepted
R1_FIT = 0.55           # expected lag-1 corr. of block means = 0.55 tau_int/L (stage 1 fit)
PB = ("--profile-blocks", M_MICRO)
B0 = 0.275              # working point beta = beta0 = 0.275

# EXACT_2SPECIES.md Part D (fixed test targets) and A.1
D1 = {4: (0.143171791569, 1.658273974923), 6: (0.148156268043, 2.401433699944),
      8: (0.151080895760, 3.114500471772)}                    # J, <n1> at beta = 0.275
D2 = {4: (0.136228052069, 0.092067580223, 2.814360179186, 0.676525755173),
      6: (0.140748375888, 0.087661832977, 4.385804223921, 0.834395158116),
      8: (0.142701073360, 0.085123080243, 5.999183488551, 0.984625821307)}  # J1 J2 n1 n2
D3 = {4: 0.201296138899, 6: 0.200101836447, 8: 0.199689232618}  # alpha2 = 0, beta1 = 0.275
RHO1_N6 = [0.313093666, 0.333499804, 0.362141254, 0.400101473, 0.453847437, 0.538750066]
B8_RATES = (0.7, 1.3, 0.4, 0.9, 0.6)                          # alpha1 alpha2 beta1 beta2 delta
B8_REF = {6: (0.177683773165, 0.161695012412, 3.040974473001, 1.986956016058),
          4: (0.182823836754, 0.171247626500, None, None)}
E4_TAUS = (10.0, 30.0, 60.0, 120.0)
E4_PERIODS = {10.0: 200000, 30.0: 200000, 60.0: 100000, 120.0: 50000}
B_PHASE = 400           # blocks of whole periods for the N = 6 driven runs


def load_exact():
    path = os.path.join(EXACT_DIR, "tasep2_exact.py")
    spec = importlib.util.spec_from_file_location("tasep2_exact", path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)          # no module-level work beyond importing tasep1
    return module


EX = load_exact()


def exact(N, a1, a2, b1, b2, d, g1=1.0, g2=1.0):
    return EX.solve(N, EX.Rates(a1, a2, b1, b2, d, g1, g2))


def read_csv_numeric(path):
    rows = [ln.strip().split(",") for ln in open(path) if not ln.startswith("#")]
    return rows[0], rows[1:]


def load_te3():
    _, rows = read_csv_numeric(TE3_CSV)
    c = np.array([int(r[0]) for r in rows])
    conf = [r[1] for r in rows]
    n1 = np.array([int(r[2]) for r in rows])
    n2 = np.array([int(r[3]) for r in rows])
    P = np.array([float(r[4]) for r in rows])
    assert np.all(c == np.arange(729))
    tau = np.array([[int(ch) for ch in s] for s in conf])        # tau_1 .. tau_6
    return {"P": P, "n1": n1, "n2": n2, "rho1": P @ (tau == 1), "rho2": P @ (tau == 2),
            "pj": {(a, b): P[(n1 == a) & (n2 == b)].sum() for a in range(7) for b in range(7 - a)}}


def load_e4():
    head, rows = read_csv_numeric(E4_CSV)
    arr = np.array(rows, dtype=float)
    spread = {}
    for ln in open(E4_CSV):
        m = re.match(r"# tau = ([\d.]+): .*spread = ([\d.eE+-]+)", ln)
        if m:
            spread[float(m.group(1))] = float(m.group(2))
    return {tau: {"n1": arr[arr[:, 0] == tau, 3], "n2": arr[arr[:, 0] == tau, 4],
                  "var1": arr[arr[:, 0] == tau, 5], "var2": arr[arr[:, 0] == tau, 6],
                  "spread": spread[tau]} for tau in E4_TAUS}


# ---- running and reading tasep2 ----------------------------------------------------------

class Run:
    """One call of tasep2: positional N alpha1 alpha2 beta1 beta2 delta t_warm T seed."""

    def __init__(self, name, N, a1, a2, b1, b2, d, t_warm, T, seed, *options):
        self.name, self.path = name, os.path.join(DATA, name + ".csv")
        self.args = [str(N)] + [repr(float(x)) for x in (a1, a2, b1, b2, d, t_warm, T)]
        self.args += [str(seed)] + [str(o) for o in options]


def drive_run(name, N, tau, periods, seed, *options, dbeta=0.1, blocks=B_PHASE):
    return Run(name, N, 1, 1, B0, B0, 1, 0, 0, seed, "--drive", B0, dbeta, tau,
               "--periods", periods, "--blocks", blocks, "--series", 0, *options)


RUNSTATS = {"fresh": set(), "reused": set()}


def execute(runs, reuse):
    todo = [r for r in runs if not (reuse and os.path.exists(r.path))]
    for r in runs:
        RUNSTATS["fresh" if r in todo else "reused"].add(r.name)

    def one(r):
        subprocess.run([getattr(r, "exe", EXE)] + r.args + ["--out", r.path], check=True,
                       stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)

    with ThreadPoolExecutor(max_workers=max(2, (os.cpu_count() or 2) - 2)) as pool:
        list(pool.map(one, todo))
    return {r.name: read_output(r.path) for r in runs}


def read_output(path):
    """Return {'header': {key: value}, section: (columns, rows)} for a tasep2 CSV."""
    out, section, columns, rows = {"header": {}}, None, None, []
    with open(path) as f:
        for line in f:
            line = line.rstrip("\n")
            if line.startswith("# ["):
                if section:
                    out[section] = (columns, rows)
                section, columns, rows = line[3:line.index("]")], None, []
            elif line.startswith("#"):
                if " = " in line:
                    key, value = line[2:].split(" = ", 1)
                    out["header"][key.strip()] = value
            elif columns is None:
                columns = line.split(",")
            else:
                rows.append(line.split(","))
    if section:
        out[section] = (columns, rows)
    return out


def table(out, section):
    return np.array([[float(x) for x in row] for row in out[section][1]])


def quantity(out, name):
    for row in out["current"][1]:
        if row[0] == name:
            return float(row[1]), float(row[2])
    raise KeyError(name)


def stat(out, name):
    for row in out["stats"][1]:
        if row[0] == name:
            return float(row[1])
    raise KeyError(name)


def pjoint(out, section="p_joint"):
    """{(n1, n2): (P, error)} of the reachable cells."""
    return {(int(r[0]), int(r[1])): (float(r[2]), float(r[3])) for r in out[section][1]}


# ---- statistics and reporting ------------------------------------------------------------

RESULTS = []
DETAILS = []


def report(test, expected, measured, passed):
    """passed: True, False, or a string such as 'reported' (no pass criterion)."""
    status = passed if isinstance(passed, str) else ("pass" if passed else "FAIL")
    RESULTS.append((test, expected, measured, status))


def check_single(test, value, err, exact_value, label=""):
    z = (value - exact_value) / err
    report(test, f"{label}{exact_value:.6g}", f"{value:.6g} +/- {err:.2g} (z = {z:+.2f})",
           abs(z) < 3)
    return z


def check_zero(test, value, err):
    return check_single(test, value, err, 0.0, "0 = ")


def chi2_numbers(z, constraints=0):
    z = np.asarray(z, dtype=float)
    dof = z.size - constraints
    c2 = float(np.sum(z ** 2))
    lo, hi = chi2.ppf([P_LO, P_HI], dof)
    return c2, dof, lo, hi


def check_many(test, z, constraints=0, what="", zmax=Z_MAX, gate=True):
    z = np.asarray(z, dtype=float)
    c2, dof, lo, hi = chi2_numbers(z, constraints)
    n3, n4 = int(np.sum(np.abs(z) > 3)), int(np.sum(np.abs(z) > zmax))
    ok = lo <= c2 <= hi and n4 == 0
    report(test, f"chi2/dof in [{lo / dof:.3f}, {hi / dof:.3f}], none > {zmax:g} sigma",
           f"chi2/dof = {c2:.1f}/{dof} = {c2 / dof:.3f}; abs(z)>3: {n3} "
           f"(exp. {0.0027 * z.size:.2f}); abs(z)>{zmax:g}: {n4}; max abs(z) = "
           f"{np.max(np.abs(z)):.2f}" + (f"; {what}" if what else ""),
           ok if gate else ("reported (diagnostic, inside interval)" if ok else
                            "reported (diagnostic, OUTSIDE interval)"))


def sokal_tau(y, c=SOKAL_C):
    """tau_int of a series in units of its spacing, Sokal's automatic window."""
    y = np.asarray(y, dtype=float) - np.mean(y)
    n = y.size
    f = np.fft.rfft(y, 2 * n)
    acf = np.fft.irfft(f * np.conj(f))[:n]
    acf /= acf[0]
    tau_W = 0.5 + np.cumsum(acf[1:n // 2])
    W = np.arange(1, n // 2)
    ok = np.nonzero(W >= c * tau_W)[0]
    return (tau_W[ok[0]], int(W[ok[0]])) if ok.size else (np.nan, np.nan)


def micro_blocks(out):
    """(lengths, columns) of [profile_blocks]: rho1_1..N, rho2_1..N, then p_n1_n2 cells."""
    cols = out["profile_blocks"][0]
    pb = table(out, "profile_blocks")
    return pb[:, 1], pb[:, 2:], cols[2:]


def slow_observables(out, data, N):
    """Block series of n1 - n2 and n1 + n2, with their exact time-weighted variances from
    the run's own p(n1, n2)."""
    n1, n2 = data[:, :N].sum(axis=1), data[:, N:2 * N].sum(axis=1)
    p = pjoint(out)
    a = np.array([k[0] for k in p]), np.array([k[1] for k in p])
    w = np.array([v[0] for v in p.values()])
    res = []
    for y, s in [(n1 - n2, a[0] - a[1]), (n1 + n2, a[0] + a[1])]:
        m = np.sum(w * s)
        res.append((y, np.sum(w * s * s) - m * m))
    return res


def block_rule(out, N):
    """Rule v2 (KMC_1SPECIES E): tau_int from 4096 micro-block means, L = 10 tau_int."""
    lens, data, _ = micro_blocks(out)
    M, l = lens.size, lens.mean()
    best = None
    for y, var in slow_observables(out, data, N):
        tau_b, W_b = sokal_tau(y)
        if not np.isfinite(tau_b):
            return {"mode": "FALLBACK", "why": "Sokal window did not converge",
                    "m": M // FALLBACK_B, "tau": np.nan, "relerr": np.nan, "W": np.nan, "l": l}
        info = {"tau": tau_b * l * y.var() / var, "W": W_b * l,
                "relerr": math.sqrt(2 * (2 * W_b + 1) / M), "l": l}
        if best is None or info["tau"] > best["tau"]:
            best = info
    if best["relerr"] > TAU_REL_MAX:
        best.update(mode="FALLBACK", why=f"tau_int error {best['relerr']:.0%} > 10 %",
                    m=M // FALLBACK_B)
    else:
        best.update(mode="AUTO", why="", m=max(1, math.ceil(L_OVER_TAU * best["tau"] / l)))
    return best


def merged_blocks(out, m):
    lens, data, _ = micro_blocks(out)
    B = lens.size // m
    w = lens[:B * m]
    return (data[:B * m] * w[:, None]).reshape(B, m, -1).sum(1) / w.reshape(B, m).sum(1)[:, None]


def lag1(y):
    y = np.asarray(y, dtype=float) - np.mean(y)
    return float(np.sum(y[:-1] * y[1:]) / np.sum(y * y))


def hotelling(X, mu):
    """One-sample Hotelling T^2 of the B x p data X against mu: (F, p-value, interval)."""
    B, p = X.shape
    d = X.mean(axis=0) - mu
    S = np.cov(X, rowvar=False)
    T2 = B * d @ np.linalg.solve(S, d)
    F = (B - p) * T2 / (p * (B - 1))
    return F, f_dist.sf(F, p, B - p), f_dist.ppf([P_LO, P_HI], p, B - p)


def t2_verdict(test, X, mu, z, zmax, extra=""):
    """T^2 gate + outlier limit; returns the p-value."""
    B, p = X.shape
    z = np.asarray(z, dtype=float)
    n4, diag = int(np.sum(np.abs(z) > zmax)), float(np.mean(z ** 2))
    if B <= p:
        report(test, f"T^2 needs B > p = {p}", f"B = {B}: RUN TOO SHORT", "RUN TOO SHORT")
        return None
    F, pval, (lo, hi) = hotelling(X, mu)
    ok = lo <= F <= hi and n4 == 0
    report(test, f"T^2: F({p},{B - p}) in two-sided 99.73 %; none > {zmax:g} sigma",
           f"F = {F:.3f} in [{lo:.3f}, {hi:.3f}]? p = {pval:.3f}; abs(z)>{zmax:g}: {n4}; "
           f"diag chi2/dof = {diag:.2f} (diagnostic){extra}", ok)
    return pval


def profile_test(test, outs, N, make_X, mu, z, zmax=Z_MAX_BLOCK):
    """T^2 test on micro-block data merged by rule v2. outs: one run, or two runs paired
    block by block (common m = max over the runs)."""
    infos = [block_rule(o, N) for o in outs]
    mode = "FALLBACK" if any(i["mode"] == "FALLBACK" for i in infos) else "AUTO"
    m = max(i["m"] for i in infos)
    blocks = [merged_blocks(o, m) for o in outs]
    X = make_X(blocks)
    B = X.shape[0]
    L = m * infos[0]["l"]
    r1 = [lag1(blk[:, :N].sum(1) - blk[:, N:2 * N].sum(1)) for blk in blocks]
    r1_exp = [R1_FIT * i["tau"] / L for i in infos]
    flags = [i["why"] for i in infos if i["why"]]
    if mode == "AUTO" and max(abs(r - e) for r, e in zip(r1, r1_exp)) > 3 / math.sqrt(B):
        flags.append("INVESTIGATE: abs(r1 - r1_expected) > 3/sqrt(B)")
    pval = t2_verdict(test, X, mu, z, zmax)
    if mode == "FALLBACK" and RESULTS[-1][3] == "pass":
        RESULTS[-1] = RESULTS[-1][:3] + ("INCONCLUSIVE",)
    DETAILS.append((test, mode, " / ".join(f"{i['tau']:.4g} +/- {i['relerr']:.0%}" for i in infos),
                    f"{L:.4g}", " / ".join(f"{L / i['tau']:.3g}" for i in infos), str(B),
                    " / ".join(f"{r:+.3f} (exp. {e:+.3f})" for r, e in zip(r1, r1_exp)),
                    "; ".join(flags)))
    return pval


def rho_cols(N):
    return slice(0, 2 * N)


def cell_cols(out, N):
    """Column indices (in the micro-block data) and keys of the p(n1, n2) cells."""
    _, _, cols = micro_blocks(out)
    idx, keys = [], []
    for k, c in enumerate(cols):
        if c.startswith("p_"):
            a, b = c[2:].split("_")
            idx.append(k)
            keys.append((int(a), int(b)))
    return np.array(idx), keys


def profile_check(test, o, N, rho1_ex, rho2_ex):
    """T^2 on the concatenated profile (rho1(1..N), rho2(1..N)) against the exact one."""
    prof = table(o, "profile")
    mu = np.concatenate([rho1_ex, rho2_ex])
    z = np.concatenate([(prof[:, 1] - rho1_ex) / prof[:, 2], (prof[:, 3] - rho2_ex) / prof[:, 4]])
    return profile_test(test, [o], N, lambda bl: bl[0][:, rho_cols(N)], mu, z)


# ---- tests --------------------------------------------------------------------------------

def test_B1(reuse):
    res = subprocess.run([MT_TEST, os.path.join(MT_DIR, "mt19937ar.out")], capture_output=True,
                         text=True)
    line = (res.stdout + res.stderr).strip().splitlines()[-1] if (res.stdout + res.stderr) else ""
    report("B1 RNG: mt_test against mt19937ar.out", "identical output", line, res.returncode == 0)


def test_B2(reuse):
    cases = {"article": (1.0, 1.0, B0, B0), "distinct": (0.7, 1.3, 0.4, 0.9)}
    runs = [Run(f"B2_{k}", 1, a1, a2, b1, b2, 1, 100, 1e6, 200 + j, "--series", 0)
            for j, (k, (a1, a2, b1, b2)) in enumerate(cases.items())]
    out = execute(runs, reuse)
    for k, (a1, a2, b1, b2) in cases.items():
        o = out[f"B2_{k}"]
        P0 = 1 / (1 + a1 / b1 + a2 / b2)
        p = pjoint(o)
        tag = f"B2 N=1 {k} (a1,a2,b1,b2)=({a1},{a2},{b1},{b2})"
        check_single(f"{tag} P0", *p[(0, 0)], P0, "P0 = ")
        check_single(f"{tag} P1", *p[(1, 0)], a1 / b1 * P0, "P1 = ")
        check_single(f"{tag} P2", *p[(0, 1)], a2 / b2 * P0, "P2 = ")
        check_single(f"{tag} J1", *quantity(o, "J1_exit"), a1 * P0, "J1 = ")
        check_single(f"{tag} J2", *quantity(o, "J2_exit"), a2 * P0, "J2 = ")


def sym_runs():
    """N = 6 (two lengths) and N = 8 at the symmetric working point (B3, B4, B9)."""
    common = ("--config-hist", "--blocks", 200, "--series", 0, *PB)
    return [Run("B3_N6", 6, 1, 1, B0, B0, 1, 1e3, 6.25e6, 301, *common),
            Run("B4_N6_long", 6, 1, 1, B0, B0, 1, 1e3, 6.25e7, 302, *common),
            Run("B3_N8", 8, 1, 1, B0, B0, 1, 1e3, 5e7, 303, *common)]


def test_B3(reuse):
    out = execute(sym_runs(), reuse)
    te3 = load_te3()
    # the stage 5 file itself against the spec values (consistency of the references)
    report("B3 reference check: TE3 file vs EXACT_2SPECIES D.1", "J, <n1>, rho1 agree to 1e-9",
           f"max dev = {max(abs(B0 * te3['rho1'][5] - D1[6][0]), abs(te3['P'] @ te3['n1'] - D1[6][1]), np.max(np.abs(te3['rho1'] - RHO1_N6))):.1e}",
           abs(B0 * te3["rho1"][5] - D1[6][0]) < 1e-9 and np.max(np.abs(te3["rho1"] - RHO1_N6)) < 1e-9)
    ex8 = exact(8, 1, 1, B0, B0, 1)
    for N, name, rho1, rho2 in [(6, "B3_N6", te3["rho1"], te3["rho2"]),
                                (6, "B4_N6_long", te3["rho1"], te3["rho2"]),
                                (8, "B3_N8", ex8["rho1"], ex8["rho2"])]:
        o = out[name]
        T = float(o["header"]["T"])
        tag = f"B3 N={N} T={T:.3g} ({stat(o, 'events'):.3g} events)"
        for q in ("J1_exit", "J2_exit"):
            check_single(f"{tag} {q}", *quantity(o, q), D1[N][0], "J = ")
        check_single(f"{tag} <n1>", *quantity(o, "n1_mean"), D1[N][1], "<n1> = ")
        profile_check(f"{tag} rho1(i), rho2(i) (p = {2 * N})", o, N, rho1, rho2)


def test_B4(reuse):
    out = execute(sym_runs(), reuse)
    te3 = load_te3()
    for name in ("B3_N6", "B4_N6_long"):
        o = out[name]
        ev = stat(o, "events")
        tag = f"B4 N=6 {ev:.3g} events"
        # primary gate: T^2 on p(n1, n2) over the 28 reachable cells, one dropped (sum = 1)
        idx, keys = cell_cols(o, 6)
        assert len(keys) == 28
        mu = np.array([te3["pj"][k] for k in keys])
        p = pjoint(o)
        z = np.array([(p[k][0] - te3["pj"][k]) / p[k][1] for k in keys])
        profile_test(f"{tag}: p(n1,n2), 28 reachable cells, T^2 with p = 27 (sum = 1)", [o], 6,
                     lambda bl: bl[0][:, idx[:-1]], mu[:-1], z, zmax=Z_MAX)
        # diagnostic: all 729 configuration probabilities (sigma from 200 blocks)
        cfg = table(o, "config")
        zc = (cfg[:, 1] - te3["P"]) / cfg[:, 2]
        rel = (cfg[:, 1] - te3["P"]) / te3["P"]
        check_many(f"{tag}: all 729 P(c), chi2 dof = 728 (diagnostic; also 4 sigma count "
                   f"vs exp. 0.046)", zc, constraints=1, gate=False,
                   what=f"abs(z)>4 expected {729 * 6.33e-5:.3f}; rms rel. err = "
                        f"{np.sqrt(np.mean(rel ** 2)):.4f}, max = {np.max(np.abs(rel)):.4f}")
    # confirmation at N = 8: 6561 configurations (diagnostic) and 45 p(n1, n2) cells (gate)
    o = out["B3_N8"]
    ex8 = exact(8, 1, 1, B0, B0, 1)
    idx, keys = cell_cols(o, 8)
    mu = np.array([ex8["p_joint"][k] for k in keys])
    p = pjoint(o)
    z = np.array([(p[k][0] - ex8["p_joint"][k]) / p[k][1] for k in keys])
    profile_test("B4 N=8: p(n1,n2), 45 reachable cells, T^2 with p = 44", [o], 8,
                 lambda bl: bl[0][:, idx[:-1]], mu[:-1], z, zmax=Z_MAX)
    cfg = table(o, "config")
    check_many("B4 N=8: all 6561 P(c), chi2 dof = 6560 (diagnostic)",
               (cfg[:, 1] - ex8["P"]) / cfg[:, 2], constraints=1, gate=False)


def test_B5(reuse):
    runs = [Run(f"B5_N{N}", N, 1, 1, 0.175, 0.375, 1, 1e3, 5e6, 500 + N, "--series", 0)
            for N in (4, 6, 8)]
    out = execute(runs, reuse)
    for N in (4, 6, 8):
        o = out[f"B5_N{N}"]
        for q, k in [("J1_exit", 0), ("J2_exit", 1), ("n1_mean", 2), ("n2_mean", 3)]:
            check_single(f"B5 asymmetric N={N} {q}", *quantity(o, q), D2[N][k])


def test_B6(reuse):
    runs = [Run(f"B6_N{N}", N, 1, 1, 1, 1, 1, 1e3, 2e6, 600 + N, "--series", 0)
            for N in (2, 4, 6, 8)]
    out = execute(runs, reuse)
    for N in (2, 4, 6, 8):
        for q in ("J1_exit", "J2_exit"):
            check_single(f"B6 beta=1 N={N} {q}", *quantity(out[f"B6_N{N}"], q),
                         (N + 1) / (2 * (2 * N + 1)), f"(N+1)/(2(2N+1)) = ")


def test_B7(reuse):
    runs = [Run(f"B7_N{N}", N, 1, 0, B0, B0, 1, 1e3, 5e6, 700 + N, "--series", 0)
            for N in (4, 6, 8)]
    runs.append(Run("B7_N100", 100, 1, 0, B0, B0, 1, 1e4, 1e6, 799, "--series", 0))
    out = execute(runs, reuse)
    for N in (4, 6, 8, 100):
        o = out[f"B7_N{N}"]
        ref = D3[N] if N in D3 else EX.t1.current(N, 1.0, B0)
        check_single(f"B7 alpha2=0 N={N} J1 vs {'D.3' if N in D3 else 'Derrida (tasep1_exact)'}",
                     *quantity(o, "J1_exit"), ref, "J = ")
        blk = table(o, "blocks")
        n_in2 = quantity(o, "J2_entry")[0]
        n2 = quantity(o, "n2_mean")[0]
        report(f"B7 alpha2=0 N={N}: species 2 never appears", "<n2> = 0, J2 = 0 exactly",
               f"<n2> = {n2!r}, J2_entry = {n_in2!r}, J2_exit = {quantity(o, 'J2_exit')[0]!r}",
               n2 == 0.0 and n_in2 == 0.0 and np.all(blk[:, 6] == 0))


def b8_runs():
    a1, a2, b1, b2, d = B8_RATES
    runs = [Run(f"B8_N{N}", N, a1, a2, b1, b2, d, 1e3, 5e6, 800 + N, "--series", 0, *PB)
            for N in (4, 6)]
    runs.append(Run("B8_N6_gamma", 6, a1, a2, b1, b2, d, 1e3, 5e6, 810, "--gamma1", 1.2,
                    "--gamma2", 0.8, "--series", 0, *PB))
    return runs


def test_B8(reuse):
    out = execute(b8_runs(), reuse)
    a1, a2, b1, b2, d = B8_RATES
    for name, N, g1, g2 in [("B8_N6", 6, 1.0, 1.0), ("B8_N4", 4, 1.0, 1.0),
                            ("B8_N6_gamma", 6, 1.2, 0.8)]:
        o = out[name]
        ex = exact(N, a1, a2, b1, b2, d, g1, g2)
        tag = f"B8 N={N} (a1,a2,b1,b2,d,g1,g2)=({a1},{a2},{b1},{b2},{d},{g1},{g2})"
        ref = B8_REF[N] if g1 == g2 == 1.0 else (ex["J1"], ex["J2"], ex["n1"], ex["n2"])
        if g1 == g2 == 1.0:          # the solver must reproduce the spec values
            dev = max(abs(ex["J1"] - ref[0]), abs(ex["J2"] - ref[1]))
            assert dev < 1e-9, f"B8 reference mismatch {dev}"
        for q, k in [("J1_exit", 0), ("J2_exit", 1), ("n1_mean", 2), ("n2_mean", 3)]:
            if ref[k] is not None:
                check_single(f"{tag} {q}", *quantity(o, q), ref[k])
        profile_check(f"{tag} rho1, rho2 (p = {2 * N})", o, N, ex["rho1"], ex["rho2"])


def test_B9(reuse):
    out = execute(sym_runs() + b8_runs(), reuse)
    for name in ("B3_N6", "B4_N6_long", "B3_N8", "B8_N6", "B8_N6_gamma"):
        o = out[name]
        blk = table(o, "blocks")       # b,t,len,J1_exit,J1_entry,J2_exit,J2_entry,n1,n2
        for sp, (ce, ci) in [("1", (3, 4)), ("2", (5, 6))]:
            dd = blk[:, ci] - blk[:, ce]
            check_zero(f"B9 {name}: J{sp}_entry - J{sp}_exit", dd.mean(),
                       dd.std(ddof=1) / np.sqrt(dd.size))
        if name.startswith("B8"):
            continue
        N = 6 if "N6" in name else 8
        for lab, dd in [("J1 - J2", blk[:, 3] - blk[:, 5]), ("<n1> - <n2>", blk[:, 7] - blk[:, 8])]:
            check_zero(f"B9 {name}: CP {lab}", dd.mean(), dd.std(ddof=1) / np.sqrt(dd.size))
        prof = table(o, "profile")
        diff = prof[:, 3] - prof[::-1, 1]
        z = diff / np.hypot(prof[:, 4], prof[::-1, 2])
        profile_test(f"B9 {name}: CP rho2(i) - rho1(N+1-i) (p = {N})", [o], N,
                     lambda bl: bl[0][:, N:2 * N] - bl[0][:, N - 1::-1], 0.0, z)


# ---- driven tests -------------------------------------------------------------------------

def phase_runs(exe=None, tag=""):
    runs = [drive_run(f"B10{tag}_tau{int(t)}", 6, t, E4_PERIODS[t], 1000 + int(t))
            for t in E4_TAUS]
    for r in runs:
        if exe:
            r.exe = exe
    return runs


def phase_block_means(o):
    pb = table(o, "phase_blocks")[:, 1:]
    K = pb.shape[1] // 2
    return pb[:, :K], pb[:, K:]


def summary(o, estimator):
    for row in o["phase_summary"][1]:
        if row[0] == estimator:
            return [float(x) for x in row[1:]]
    raise KeyError(estimator)


def b10_checks(out, tag, label, collect=None):
    e4 = load_e4()
    for t in E4_TAUS:
        o = out[f"B10{tag}_tau{int(t)}"]
        ph = table(o, "phase")
        ex = e4[t]
        name = f"B10{label} N=6 tau={t:g} ({int(o['header']['periods'].split()[0])} periods)"
        zs = []
        for i in (0, 25, 50, 75):
            zs.append(check_single(f"{name}: <n1>(t_{i}) stroboscopic", ph[i, 2], ph[i, 3],
                                   ex["n1"][i], "<n1> = "))
        sp = summary(o, "stroboscopic")
        zs.append(check_single(f"{name}: spread Delta-bar stroboscopic", sp[0], sp[1],
                               ex["spread"], "Delta-bar = "))
        # diagnostic: whole stroboscopic n1 curve, T^2 over 100 phase points
        n1b, _ = phase_block_means(o)
        z = (ph[:, 2] - ex["n1"]) / ph[:, 3]
        F, pval, (lo, hi) = hotelling(n1b, ex["n1"])
        report(f"{name}: whole <n1>(t_i) curve, 100 points, T^2 (diagnostic)",
               "F(100, B-100) in two-sided 99.73 %",
               f"F = {F:.3f} in [{lo:.3f}, {hi:.3f}]? p = {pval:.3f}; max abs(z) = "
               f"{np.max(np.abs(z)):.2f}", "reported (diagnostic, inside interval)" if lo <= F <= hi
               else "reported (diagnostic, OUTSIDE interval)")
        if collect is not None:
            collect.append(zs)
        if not label:
            # binned estimator: difference from the stroboscopic one, and its own reference,
            # the exact curve averaged over the bin (trapezoid of the exact t_i, t_i+1 values)
            trap = 0.5 * (ex["n1"] + np.roll(ex["n1"], -1))
            zb = (ph[:, 10] - trap) / ph[:, 11]
            zbs = (ph[:, 10] - ex["n1"]) / ph[:, 11]
            spb = summary(o, "binned")
            report(f"{name}: binned vs stroboscopic estimator (size of the smoothing)",
                   "reported; binned should match the bin-averaged exact curve",
                   f"max_i abs(bin - strobe) = {np.max(np.abs(ph[:, 10] - ph[:, 2])):.4f} "
                   f"(exact: {np.max(np.abs(trap - ex['n1'])):.4f}); binned vs bin-averaged "
                   f"exact: diag chi2/100 = {np.mean(zb ** 2):.2f}, vs point exact: "
                   f"{np.mean(zbs ** 2):.2f}; spread binned - strobe = {spb[0] - sp[0]:+.2e}",
                   "reported")


def test_B10(reuse):
    out = execute(phase_runs(), reuse)
    b10_checks(out, "", "")


def cp_check(test, o, zmax=Z_MAX):
    """B11: <n1>(t_i + tau/2) - <n2>(t_i) = 0, i = 0..K/2-1, by T^2 over the block means."""
    n1b, n2b = phase_block_means(o)
    K = n1b.shape[1]
    X = n1b[:, K // 2:] - n2b[:, :K // 2]
    ph = table(o, "phase")
    d = ph[K // 2:, 2] - ph[:K // 2, 4]
    z = d / (X.std(axis=0, ddof=1) / np.sqrt(X.shape[0]))
    r1 = max(abs(lag1(n1b[:, i])) for i in (0, K // 4, K // 2))
    return t2_verdict(test, X, 0.0, z, zmax, extra=f"; max lag-1 of block means = {r1:.3f}"
                      f" (3/sqrt(B) = {3 / math.sqrt(X.shape[0]):.3f})")


def b200_run():
    return drive_run("B11_N200_tau1000", 200, 1000.0, 20000, 1100, blocks=100)


def test_B11(reuse):
    out = execute(phase_runs() + [b200_run()], reuse)
    for t in E4_TAUS:
        cp_check(f"B11 CP identity N=6 tau={t:g}: n1(t+tau/2) - n2(t), 50 points",
                 out[f"B10_tau{int(t)}"])
    o = out["B11_N200_tau1000"]
    cp_check("B11 CP identity N=200 tau=1000 dbeta=0.1 (20000 periods, 100 blocks of 200)", o)
    # ergodicity over the period: the time average over whole periods is CP-symmetric
    check_zero("B11 N=200 ergodicity: time-averaged <n1> - <n2>", *quantity(o, "n1_minus_n2"))
    pf, pj = pjoint(o, "p_folded"), pjoint(o)
    asym = sum(abs(pj[k][0] - pf[k][0]) for k in pj)
    report("B11 N=200 ergodicity: sum abs(p - p_folded) (unfolded vs folded histogram)",
           "small (both lobes visited)", f"{asym:.3f} (0 = symmetric, 1 = one lobe only)",
           "reported")


def test_B12(reuse):
    te3 = load_te3()
    Ts = 10.0 ** np.arange(4.0, 6.01, 0.5)
    runs = [Run(f"B12_T{T:.0f}_s{s}", 6, 1, 1, B0, B0, 1, 1e3, T, 12000 + 100 * j + s,
                "--series", 0) for j, T in enumerate(Ts) for s in range(20)]
    Ps = [1000, 3160, 10000, 31620, 100000]
    runs += [drive_run(f"B12_P{P}_s{s}", 6, 30.0, P, 12500 + 100 * j + s, blocks=20)
             for j, P in enumerate(Ps) for s in range(20)]
    out = execute(runs, reuse)
    J_ex = D1[6][0]
    ex30 = load_e4()[30.0]["n1"]
    rows = []
    for label, xs, get in [
        ("J1 (constant rates, N=6)", Ts,
         lambda x, s: quantity(out[f"B12_T{x:.0f}_s{s}"], "J1_exit")[0] - J_ex),
        ("<n1>(t_i) (drive tau=30, rms over 100 phases)", np.array(Ps, float),
         lambda x, s: np.sqrt(np.mean((table(out[f"B12_P{int(x)}_s{s}"], "phase")[:, 2] - ex30) ** 2)))]:
        rms = np.array([np.sqrt(np.mean([get(x, s) ** 2 for s in range(20)])) for x in xs])
        w = np.full(xs.size, 2 * 20.0)            # sigma(log rms) = 1/sqrt(2*20)
        X = np.vstack([np.ones(xs.size), np.log(xs)]).T
        cov = np.linalg.inv(X.T @ (w[:, None] * X))
        coef = cov @ X.T @ (w * np.log(rms))
        slope, err = coef[1], np.sqrt(cov[1, 1])
        report(f"B12 slope of rms error vs run length: {label}", "-0.5",
               f"{slope:.3f} +/- {err:.3f} (z = {(slope + 0.5) / err:+.2f}); rms = "
               + ", ".join(f"{r:.2g}" for r in rms), abs(slope + 0.5) < 3 * err)
        rows += [(label, x, r) for x, r in zip(xs, rms)]
    with open(os.path.join(DATA, "B12_summary.csv"), "w") as f:
        f.write("# B12: rms deviation from exact over 20 seeds vs run length (T or periods)\n")
        f.write("quantity,length,rms\n")
        f.writelines(f"{q},{x!r},{r!r}\n" for q, x, r in rows)


def plateau(values, T):
    x, rows = np.asarray(values, dtype=float), []
    while x.size >= 10:
        rows.append((T / x.size, x.size, x.std(ddof=1) / np.sqrt(x.size)))
        x = 0.5 * (x[0::2][: x.size // 2] + x[1::2][: x.size // 2])
    return np.array(rows)


def tau_int_series(series, dt):
    y = series - series.mean()
    n = y.size
    f = np.fft.rfft(y, 2 * n)
    c = np.fft.irfft(f * np.conj(f))[:n] / np.arange(n, 0, -1)
    c /= c[0]
    first_zero = np.argmax(c <= 0) if np.any(c <= 0) else n
    return dt * (c[:first_zero].sum() - 0.5)


def b13_runs():
    runs = [Run(f"B13_s{s}", 100, 1, 1, B0, B0, 1, 1e5, 1e7, 1300 + s, "--series", 0)
            for s in range(20)]
    runs += [Run(f"B13chk_s{s}", 100, 1, 1, B0, B0, 1, 1e5, 1e7, 1330 + s, "--series", 0)
             for s in range(20)]          # second, independent set of 20 seeds
    runs += [Run("B13_plateau", 100, 1, 1, B0, B0, 1, 1e5, 1e7, 1399, "--blocks", 2560,
                 "--series", 100000),
             Run("B13_warm2", 100, 1, 1, B0, B0, 1, 2e5, 1e7, 1398, "--series", 0)]
    return runs


def test_B13(reuse):
    out = execute(b13_runs(), reuse)
    lo, hi = chi2.ppf([P_LO, P_HI], 19)
    for q, pre in [(q, pre) for pre in ("B13_s", "B13chk_s")
                   for q in ("J1_exit", "J2_exit", "n1_mean", "n2_mean", "n1_minus_n2")]:
        v = np.array([quantity(out[f"{pre}{s}"], q) for s in range(20)])
        mean = np.average(v[:, 0], weights=v[:, 1] ** -2)
        c2 = np.sum(((v[:, 0] - mean) / v[:, 1]) ** 2)
        report(f"B13 N=100 beta=0.275 {q}: scatter of 20 seeds ({'set 1' if pre == 'B13_s' else 'set 2'}) vs quoted errors (T = 1e7)",
               f"chi2/19 in [{lo / 19:.2f}, {hi / 19:.2f}]",
               f"chi2/dof = {c2:.1f}/19 = {c2 / 19:.2f}; mean = {mean:.5g} +/- "
               f"{np.sum(v[:, 1] ** -2) ** -0.5:.2g}; std/mean quoted = "
               f"{v[:, 0].std(ddof=1) / v[:, 1].mean():.2f}", lo <= c2 <= hi)
        if q == "n1_minus_n2":
            check_zero(f"B13 N=100 CP: <n1> - <n2>, mean of 20 seeds ({'set 1' if pre == 'B13_s' else 'set 2'})", mean,
                       np.sum(v[:, 1] ** -2) ** -0.5)
    o = out["B13_plateau"]
    blk, T = table(o, "blocks"), 1e7
    for col, q in [(3, "J1_exit"), (7, "n1_mean")]:
        pl = plateau(blk[:, col], T)
        report(f"B13 plateau {q}: block error vs number of blocks (2560 re-binned)",
               "plateau (no criterion)", " ".join(f"B{int(B)}:{e:.2g}" for _, B, e in pl[::-1][:8]),
               "reported")
    ser = table(o, "series")
    rel = 1 / np.sqrt(2 * 19)
    for k, q, col in [(1, "n1_mean", 7), (None, "n1+n2", None)]:
        y = ser[:, 1] if k else ser[:, 1] + ser[:, 2]
        tau = tau_int_series(y, ser[1, 0] - ser[0, 0])
        e_tau = np.sqrt(2 * tau * y.var() / T)
        vals = blk[:, 7] if k else blk[:, 7] + blk[:, 8]
        e_blk = plateau(vals, T)
        e20 = e_blk[e_blk[:, 1] == 20, 2][0]
        report(f"B13 {q}: block error (B=20) vs sqrt(2 tau_int Var/T)",
               f"ratio 1 within 3 x {rel:.2f}", f"tau_int = {tau:.4g}, ratio = {e20 / e_tau:.2f}",
               abs(e20 / e_tau - 1) < 3 * rel)
    o2 = out["B13_warm2"]
    for q in ("J1_exit", "n1_mean"):
        (m1, e1), (m2, e2) = quantity(out["B13_s0"], q), quantity(o2, q)
        check_zero(f"B13 warm-up: {q} with t_warm = 2e5 minus t_warm = 1e5", m2 - m1, np.hypot(e1, e2))


def folded_blocks(o):
    """Block vectors of the coarse folded histogram from the instantaneous n1(t), n2(t)
    series (u = max, v = min, cells of 10 x 10 particles). Block length 10 tau_int of
    n1 - n2 (Sokal window on the series)."""
    ser = table(o, "series")
    d = ser[:, 1] - ser[:, 2]
    tau, _ = sokal_tau(d)
    m = max(1, math.ceil(L_OVER_TAU * tau))
    u, v = np.maximum(ser[:, 1], ser[:, 2]) // 10, np.minimum(ser[:, 1], ser[:, 2]) // 10
    cell = (u * 11 + v).astype(int)
    B = cell.size // m
    H = np.zeros((B, 121))
    for b in range(B):
        H[b] = np.bincount(cell[b * m:(b + 1) * m], minlength=121) / m
    return H, tau * (ser[1, 0] - ser[0, 0]), m


def two_sample_t2(Xa, Xb):
    Ba, Bb, p = Xa.shape[0], Xb.shape[0], Xa.shape[1]
    d = Xa.mean(0) - Xb.mean(0)
    S = ((Ba - 1) * np.cov(Xa, rowvar=False) + (Bb - 1) * np.cov(Xb, rowvar=False)) / (Ba + Bb - 2)
    T2 = Ba * Bb / (Ba + Bb) * d @ np.linalg.solve(S, d)
    nu = Ba + Bb - p - 1
    F = nu * T2 / (p * (Ba + Bb - 2))
    return F, f_dist.sf(F, p, nu), f_dist.ppf([P_LO, P_HI], p, nu), p, nu


def test_B14(reuse):
    runs = [Run(f"B14_{init}", 100, 1, 1, B0, B0, 1, 1e5, 1e7, 1400 + k, "--init", init,
                "--series", 200000) for k, init in enumerate(("empty", "all1", "all2"))]
    out = execute(runs, reuse)
    H = {k: folded_blocks(out[f"B14_{k}"]) for k in ("empty", "all1", "all2")}
    pooled = np.mean(np.vstack([H[k][0] for k in H]), axis=0)
    keep = np.nonzero(pooled > 0.005)[0]               # cells with > 0.5 % probability

    def reduce(X):                                     # kept cells + rest, last one dropped
        rest = 1.0 - X[:, keep].sum(1)
        return np.c_[X[:, keep], rest][:, :-1]
    for k in ("all1", "all2"):
        F, pval, (lo, hi), p, nu = two_sample_t2(reduce(H["empty"][0]), reduce(H[k][0]))
        report(f"B14 N=100 folded p(n1,n2) (10x10 cells, {len(keep)} kept + rest): empty vs {k}",
               f"two-sample T^2: F({p},{nu}) in two-sided 99.73 %",
               f"F = {F:.3f} in [{lo:.3f}, {hi:.3f}]? p = {pval:.3f}; B = "
               f"{H['empty'][0].shape[0]} / {H[k][0].shape[0]}, tau_int(n1-n2) = "
               f"{H['empty'][1]:.4g} / {H[k][1]:.4g}", lo <= F <= hi)
    for k in ("empty", "all1", "all2"):
        check_zero(f"B14 N=100 init {k}: <n1> - <n2> (unfolded, T = 1e7)",
                   *quantity(out[f"B14_{k}"], "n1_minus_n2"))


def test_B15(reuse):
    a1, a2, b1, b2, d = B8_RATES
    runs = [Run("B15_naive_N6", 6, 1, 1, B0, B0, 1, 1e3, 6.25e6, 1500, "--method", "naive",
                "--series", 0, *PB),
            Run("B15_naive_B8", 6, a1, a2, b1, b2, d, 1e3, 5e6, 1501, "--method", "naive",
                "--series", 0, *PB)]
    out = execute(runs + sym_runs() + b8_runs(), reuse)
    te3 = load_te3()
    ex8 = exact(6, a1, a2, b1, b2, d)
    for name, bkl, J, rho1, rho2 in [("B15_naive_N6", "B3_N6", (D1[6][0], D1[6][0]),
                                      te3["rho1"], te3["rho2"]),
                                     ("B15_naive_B8", "B8_N6", (ex8["J1"], ex8["J2"]),
                                      ex8["rho1"], ex8["rho2"])]:
        nv, bk = out[name], out[bkl]
        for q, ref in zip(("J1_exit", "J2_exit"), J):
            check_single(f"{name} naive {q} vs exact", *quantity(nv, q), ref)
            (m1, e1), (m2, e2) = quantity(nv, q), quantity(bk, q)
            check_zero(f"{name} {q}: naive - bkl", m1 - m2, np.hypot(e1, e2))
        profile_check(f"{name} naive rho1, rho2 vs exact (p = 12)", nv, 6, rho1, rho2)
        report(f"{name} cost (recorded, no criterion)", "-",
               f"naive: {stat(nv, 'attempts'):.3g} attempts, {stat(nv, 'rejected'):.3g} rejected "
               f"({stat(nv, 'rejected') / stat(nv, 'attempts'):.1%}), {stat(nv, 'cpu_seconds'):.3g} s; "
               f"bkl: {stat(bk, 'events'):.3g} events, {stat(bk, 'cpu_seconds'):.3g} s (same T)",
               "reported")


SHARED = ["current", "profile", "p_joint", "p_folded", "blocks"]


def test_B16(reuse):
    base = (8, 1, 1, B0, B0, 1, 1e3, 1e5, 1600)
    variants = {"plain": ("--series", 0), "cond": ("--series", 0, "--cond"),
                "pblocks": ("--series", 0, "--profile-blocks", 256),
                "config": ("--series", 0, "--config-hist"), "series": ("--series", 5000),
                "all": ("--series", 5000, "--cond", "--profile-blocks", 256, "--config-hist")}
    runs = [Run(f"B16_{k}", *base, *v) for k, v in variants.items()]
    dvar = {"dplain": (), "dcond": ("--cond",), "dpblocks": ("--profile-blocks", 64),
            "dall": ("--cond", "--profile-blocks", 64, "--config-hist")}
    runs += [drive_run(f"B16_{k}", 6, 30.0, 2000, 1601, *v, blocks=20) for k, v in dvar.items()]
    out = execute(runs, False)
    for k in list(variants)[1:]:
        same = all(out["B16_plain"][s] == out[f"B16_{k}"][s] for s in SHARED)
        report(f"B16 steady N=8: --{k} vs plain, same seed (J, rho, p, folded, blocks)",
               "bit-identical text", f"identical = {same}", same)
    for k in list(dvar)[1:]:
        same = all(out["B16_dplain"][s] == out[f"B16_{k}"][s]
                   for s in SHARED + ["phase", "phase_summary", "phase_blocks"])
        report(f"B16 driven N=6 tau=30: {k[1:]} vs plain, same seed (+ phase sections)",
               "bit-identical text", f"identical = {same}", same)


def test_B17(reuse):
    runs = [Run(f"B17_rep{k}", 6, 0.7, 1.3, 0.4, 0.9, 0.6, 10, 1e5, 1700, "--series", 100,
                "--cond", "--config-hist", "--profile-blocks", 64) for k in (1, 2)]
    runs += [drive_run(f"B17_drep{k}", 6, 30.0, 1000, 1701, "--cond", blocks=20) for k in (1, 2)]
    out = execute(runs, False)
    for a, b in [("B17_rep1", "B17_rep2"), ("B17_drep1", "B17_drep2")]:
        keys = [k for k in out[a] if k not in ("header", "stats")]
        same = all(out[a][k] == out[b][k] for k in keys)
        st = [r for r in out[a]["stats"][1] if not r[0].startswith(("cpu", "events_per"))] == \
             [r for r in out[b]["stats"][1] if not r[0].startswith(("cpu", "events_per"))]
        report(f"B17 reproducibility {a[4:-1]}: same seed twice, all sections but CPU time",
               "bit-identical text", f"identical = {same and st}", same and st)


# ---- sensitivity of B10 / B11 to drive errors (scratch builds, KMC_2SPECIES G) -----------

DRIVE_BODY = "    double s = (half % 2 == 0) ? 1.0 : -1.0;\n" \
             "    r->beta1 = P->beta0 - P->dbeta * s;\n" \
             "    r->beta2 = P->beta0 + P->dbeta * s;\n"
SCRATCH = {
    "swap": ("half-periods exchanged (s = -1 first)",
             DRIVE_BODY.replace("? 1.0 : -1.0", "? -1.0 : 1.0")),
    "b2fixed": ("beta2 not driven (beta2 = beta0 always)",
                DRIVE_BODY.replace("P->beta0 + P->dbeta * s", "P->beta0")),
}


def build_scratch(key):
    src = open(os.path.join(HERE, "tasep2.c")).read()
    assert src.count(DRIVE_BODY) == 1, "set_drive_rates body not found"
    path = os.path.join(DATA, f"scratch_{key}.c")
    with open(path, "w") as f:
        f.write(src.replace(DRIVE_BODY, SCRATCH[key][1]))
    exe = os.path.join(DATA, f"scratch_{key}{EXT}")
    subprocess.run(["gcc", "-O2", "-std=c11", "-Wall", "-Wextra", "-I", MT_DIR, "-o", exe, path,
                    os.path.join(MT_DIR, "mt19937ar_lib.c"), "-lm"], check=True)
    return exe


def test_S(reuse):
    te3 = load_te3()
    for key, (desc, _) in SCRATCH.items():
        exe = build_scratch(key)
        runs = phase_runs(exe, f"S{key}")
        st = Run(f"S{key}_B3_N6", 6, 1, 1, B0, B0, 1, 1e3, 6.25e6, 301, "--series", 0, *PB)
        st.exe = exe
        out = execute(runs + [st], reuse)
        n0, d0 = len(RESULTS), len(DETAILS)
        o = out[st.name]
        check_single(f"S[{key}] B3 N=6 J1 (must still pass)", *quantity(o, "J1_exit"), D1[6][0])
        profile_check(f"S[{key}] B3 N=6 rho1, rho2 (must still pass)", o, 6, te3["rho1"], te3["rho2"])
        zs = []
        b10_checks(out, f"S{key}", f"[{key}]", collect=zs)
        for t in E4_TAUS:
            cp_check(f"S[{key}] B11 CP identity N=6 tau={t:g}", out[f"B10S{key}_tau{int(t)}"])
        mine = RESULTS[n0:]
        b3 = [r[3] for r in mine if " B3 " in r[0]]
        b10 = [r[3] for r in mine if r[0].startswith(f"B10[{key}]") and "diagnostic" not in r[3]]
        b11 = [r[3] for r in mine if " B11 " in r[0]]
        del RESULTS[n0:]
        del DETAILS[d0:]
        maxz = max(abs(z) for row in zs for z in row)
        report(f"S[{key}] scratch build, {desc}: B3 / B10 / B11",
               "B3 pass; B10 FAIL" + ("; B11 pass (time shift keeps CP)" if key == "swap"
                                      else "; B11 FAIL"),
               f"B3: {b3.count('pass')}/{len(b3)} pass; B10: {b10.count('FAIL')}/{len(b10)} FAIL "
               f"(max abs(z) = {maxz:.1f}); B11: {b11.count('FAIL')}/{len(b11)} FAIL",
               "reported (sensitivity demonstrated)" if all(s == "pass" for s in b3)
               and b10.count("FAIL") > 0 and ((b11.count("FAIL") == 0) if key == "swap"
                                              else b11.count("FAIL") > 0)
               else "FAIL (sensitivity not as expected)")


def test_B18(reuse):
    """Compact version ('-- Plain Codes/tasep2.c') vs teaching version: same input and seed
    must give identical output, all sections except the CPU time (KMC_2SPECIES, file 2)."""
    cases = {
        "all_options_N6": (6, 0.7, 1.3, 0.4, 0.9, 0.6, 10, 1e5, 1800, "--gamma1", 1.2,
                           "--gamma2", 0.8, "--series", 100, "--cond", "--config-hist",
                           "--profile-blocks", 64),
        "drive_N6": (6, 1, 1, B0, B0, 1, 0, 0, 1801, "--drive", B0, 0.1, 30, "--periods", 2000,
                     "--blocks", 20, "--cond", "--profile-blocks", 32),
        "naive_all1_N5": (5, 1, 1, B0, B0, 1, 10, 1e5, 1802, "--method", "naive", "--init", "all1"),
        "N1": (1, 1, 1, B0, B0, 1, 10, 1e5, 1803),
        "alpha2_0_all2_N40": (40, 1, 0, B0, B0, 1, 10, 1e5, 1804, "--init", "all2", "--cond",
                              "--blocks", 37),
        "drive_naive_N8": (8, 1, 1, 0, 0, 1, 0, 0, 1805, "--drive", B0, 0.05, 60, "--periods", 600,
                           "--blocks", 30, "--method", "naive", "--phase-bins", 50,
                           "--warm-periods", 3),
    }
    runs = []
    for name, args in cases.items():
        for tag, exe in [("teach", EXE), ("plain", EXE_PLAIN)]:
            r = Run(f"B18_{name}_{tag}", *args)
            r.exe = exe
            runs.append(r)
    out = execute(runs, False)
    bad = []
    keep = lambda o: [r for r in o["stats"][1] if not r[0].startswith(("cpu", "events_per"))]
    for name in cases:
        o1, o2 = out[f"B18_{name}_teach"], out[f"B18_{name}_plain"]
        keys = (set(o1) | set(o2)) - {"header", "stats"}
        h1 = {k: v for k, v in o1["header"].items() if not k.startswith(("program", "command"))}
        h2 = {k: v for k, v in o2["header"].items() if not k.startswith(("program", "command"))}
        if any(o1.get(k) != o2.get(k) for k in keys) or keep(o1) != keep(o2) or h1 != h2:
            bad.append(name)
    report(f"B18 compact vs teaching version, {len(cases)} cases (all options, drive, naive, "
           "N = 1, alpha2 = 0)", "identical output except CPU time",
           f"differing cases: {bad if bad else 'none'}", not bad)


NOTES = """\
## Notes and design choices (stage 6, 2026-11-28; all approved by the user on 2026-11-28)

- Independent corroboration of B4: a separate reference BKL code, written independently by
  the user during stage 5, gives an rms relative error of 0.0158 on the 729 probabilities at
  N = 6 with 1e7 events; tasep2.c gives 0.0160 at 9.98e6 events (spec Part E: 0.016). Two
  independent implementations agree on the full distribution.
- B4: primary gate = Hotelling T^2 on p(n1,n2) over the 28 reachable cells, one cell dropped
  (sum = 1), p = 27, block vectors from 4096 profile blocks merged by rule v2. The 729-state
  chi^2 uses sigma from 200 equal blocks (t(199), close to Gaussian) and is a diagnostic: the
  configuration probabilities of one run are correlated (a lobe-occupation fluctuation moves
  all high-P states together), so chi^2(728) is not their exact distribution.
- **N = 8 run lengthened after a diagnostic failed: the evidence.** The first N = 8 run
  (1e7 events) gave a 6561-state chi^2/dof = 1.142, outside its diagnostic interval
  [0.948, 1.053] (a diagnostic, not a gate; the gate, T^2 on the 45 p(n1,n2) cells, passed),
  and CP <n1> - <n2> at z = -2.76. Rechecks before changing anything: (i) two independent
  1e8-event seeds gave chi^2/dof = 1.006 and 1.007; (ii) 40 independent seeds of the 1e7-event
  run gave z(<n1> - <n2>) with mean +0.32 and rms 1.05 (unbiased, honest errors). So the
  excess was the correlation of the high-probability states in a short run, not a bias; the
  N = 8 run was then lengthened to 1e8 events (this report: chi^2/dof = 0.994).
- B8: beyond the listed gamma1 = gamma2 = 1 values, the case gamma1 = 1.2, gamma2 = 0.8 (exact
  solver reference) is tested, so that the two hop classes have different rates too. The
  corrected spec (KMC_2SPECIES.md, B8 row) now asks for exactly this: "Run the listed point,
  and a second with gamma1 != gamma2 (e.g. 1.2 and 0.8) so the two hop classes differ too".
- B10: stroboscopic estimator (instantaneous configuration at t_i = i tau/100) against the
  Floquet values of E4; the binned estimator is reported alongside. It agrees with the exact
  curve averaged over each bin, and differs from the point values by up to 0.08 (tau = 120).
- B11 tests the CP STRUCTURE of the drive, not its phase. Exchanging the half-periods
  (s = -1 first) shifts the periodic state by tau/2, P'(t) = P(t + tau/2), and the CP identity
  <n1>(t + tau/2) = <n2>(t) is invariant under that shift, so B11 cannot fail for that fault;
  only B10 sees it (max |z| = 574). A second scratch fault that breaks the CP structure
  (beta2 left at beta0) fails B10 and all four B11 checks. B3 passes in both scratch builds.
  The user's corrected spec states the same (KMC_2SPECIES.md, "Correction (2026-11-29): B10
  and B11 do not have the same reach"): "B11 therefore cannot detect a phase or sign error in
  the drive; it tests the drive's CP structure, not its phase", with the two scratch builds
  "1. half-periods exchanged -> must fail B10, pass B11, pass B3; 2. a fault that breaks the
  CP structure (e.g. beta2 left at beta0, undriven) -> must fail both B10 and B11, and still
  pass B3". The S rows of this report are those two builds.
- B11 at N = 200: tau = 1000 (tau/N = 5, where [YY] find large-scale hysteresis), dbeta = 0.1,
  20000 periods in 100 blocks of 200 periods. A first try with blocks of 20 periods had a lag-1
  correlation of 0.27 between block means, so the blocks were made longer (lag-1 now 0.03).
- B13: two independent sets of 20 seeds; with sigma from 20 blocks the expected chi^2/19 is
  about 19/17 = 1.12, not 1. Set 1 is high but inside the interval, set 2 is close to it.
- B14: the folded p(n1,n2) at N = 100 has ~2500 cells; it is coarse-grained to 10 x 10 cells of
  (max(n1,n2), min(n1,n2)) built from the instantaneous series (200000 points), cells with
  > 0.5 % kept, the rest pooled, one dropped; two-sample Hotelling T^2 with blocks of 10 tau_int.
- Folded histogram: [p(n1,n2) + p(n2,n1)]/2, normalised; the corrected spec (KMC_2SPECIES.md
  Part C) reads "Folded histogram [p(n1,n2) + p(n2,n1)] / 2 -- the average, so it stays
  normalised".
- B18: the compact version '-- Plain Codes/tasep2.c' must reproduce every output section of
  the teaching version exactly (header lines naming the program and the CPU time excepted).
"""


TESTS = {"B1": test_B1, "B2": test_B2, "B3": test_B3, "B4": test_B4, "B5": test_B5,
         "B6": test_B6, "B7": test_B7, "B8": test_B8, "B9": test_B9, "B10": test_B10,
         "B11": test_B11, "B12": test_B12, "B13": test_B13, "B14": test_B14, "B15": test_B15,
         "B16": test_B16, "B17": test_B17, "S": test_S, "B18": test_B18}


def main(argv):
    reuse = "--reuse" in argv
    chosen = [a for a in argv if not a.startswith("--")] or list(TESTS)
    os.makedirs(DATA, exist_ok=True)
    t0 = time.perf_counter()
    for name in chosen:
        TESTS[name](reuse)
    wall = time.perf_counter() - t0
    lines = [NOTES, "| test | expected | measured +/- error | pass/fail |", "|---|---|---|---|"]
    lines += [f"| {t} | {e} | {m} | {p} |" for t, e, m, p in RESULTS]
    if DETAILS:
        lines += ["", "T^2 tests: block-length rule v2 (slow observables n1 - n2 and n1 + n2)", "",
                  "| test | mode | tau_int +/- rel. err. | L | L/tau_int | B | r1 | notes |",
                  "|---|---|---|---|---|---|---|---|"]
        lines += ["| " + " | ".join(row) + " |" for row in DETAILS]
    counts = {}
    for r in RESULTS:
        key = r[3].split(" ")[0]
        counts[key] = counts.get(key, 0) + 1
    lines += ["", ", ".join(f"{v} {k}" for k, v in counts.items())
              + f"; wall time {wall:.0f} s for {len(RUNSTATS['fresh'])} fresh runs "
              f"({len(RUNSTATS['reused'] - RUNSTATS['fresh'])} outputs reused with --reuse)",
              "Runtime reference: a fresh full run (no --reuse) does 295 runs in 550 s wall (B18 adds 12 runs of < 1 s), "
              "991 s CPU, on 2 workers of a 4-core cloud container (2026-11-28); about "
              "1.2-1.5e7 BKL events per CPU second."]
    text = "\n".join(lines)
    print(text)
    with open(os.path.join(DATA, "test_report_kmc2.md"), "w") as f:
        f.write(text + "\n")
    return 0 if set(counts) <= {"pass", "reported"} else 1


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
