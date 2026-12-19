"""test_largeN.py - tests L1-L45 of stage 8 (LARGEN_2SPECIES.md Part F).

  python test_largeN.py --quick        L1-L4, L9, L11, L18, L19, L42-L44, L33 at N = 4, 6 (< 5 min)
  python test_largeN.py L5 L12         only these tests (TL1 = L19-L26, TL2 = L13-L17,
                                       RI = L7-L9, L11, L18 on every R1 / R2 run, TL4 = L34-L39
                                       at N >= 20, SC = rows of the parts not done (scope))
  python test_largeN.py                every test implemented so far
  --runs-only   make the run files of the chosen tests and stop (on the PC: C runs only)
  --no-run      never start tasep2; analyse existing files (cloud analysis of PC runs)

Runs that are missing are made by largeN.execute (deterministic names, Part G); existing
current files are reused. Results are merged into data/test_report_largeN.md (one row per
test line, newest result wins); the readings of the published figures (Part E) are written
at the top of the report BEFORE any comparison (rule: never adjust a reading afterwards).
Run in the cloud or with a python.org install, not in Spyder's runtime Python.

Pass rules (KMC_2SPECIES Part F): single number |z| < 3; independent sets chi^2 inside the
two-sided 99.73 % interval of chi^2_dof and no |z| > 4 (5.10 when sigma comes from 20
blocks, t(19)); 'report' = number recorded, no pass/fail.
"""

import glob
import hashlib
import math
import os
import re
import struct
import subprocess
import sys
import time

import numpy as np
from scipy.stats import chi2, norm
from scipy.stats import f as f_dist
from scipy.stats import t as t_dist

import largeN as L

REPORT = os.path.join(L.DATA, "test_report_largeN.md")
REPORT_TITLE = "Test report, stage 8 (two species, large N)"    # write_report (stage-neutral)
ROW_PREFIX = "| L"                                               # rows merged by write_report
P_LO, P_HI = 0.00135, 0.99865
Z_MAX_BLOCK = 5.10
RESULTS = []          # (test id, description, expected, measured, verdict)

# ---- Part E readings: written into the report before any comparison (rule 4) ----------------
READINGS = """\
## Readings of the published figures (written before any comparison; never adjusted)

Source of each number: the crop in `Ref Figures/` (rendered with PyMuPDF at 3x from the PDF in
`Phys 371 Proje/`), or the vector read-out of `digitize_ref_figs.py`. Uncertainty = half the
drawn line or marker band plus the spread between curves that cannot be told apart.

**[YY] Figs. 1-2 (`digitize_ref_figs.py`, vector paths).** Printed output equals Part E.1
exactly: Fig. 2 sums 28.75 (99 points), 39.00, 44.00, 49.00, 54.00, 59.00, 64.00, 69.00, 79.00;
Fig. 1 extents (a) 75 %: n1 22..143, n2 24..142; 25 %: n1 28..92, n2 27..91; (b) 75 %: n1 23..150
(two pieces, n2 23..150); 25 %: three pieces, n1 27..146, n2 26..144; (c) 75 %: n1 20..158,
n2 20..156; 25 %: tip n1 88..151 / n2 24..36 and mirror pieces n1 24..35 / n2 95..152;
(d) 75 %: n1 108..158, n2 20..40; 25 %: n1 134..152, n2 25..34. x_s, rho(10), rho(90) recomputed
from YY_fig2_digitized.csv equal the Part E.1 table (rho(90) of n1 = 30 and 50: 0.433 and 0.730
by linear interpolation vs 0.434 and 0.729 in the table, i.e. +-0.001 rounding).

**[AHR] Fig. 3** (beta = 0.3, f_L(d) - f_L(0), envelope of the L = 200, 400, 600, 1000 curves,
which overlap at this resolution; pixel read-out, both sides averaged):
|d| = 0.15: 0.0024 +- 0.0005; 0.25: 0.0058 +- 0.0006; 0.35: 0.0100 +- 0.0008;
0.45: 0.0136 +- 0.0014; 0.55: 0.0196 +- 0.0015. Single minimum at d = 0.

**[AHR] Fig. 4** (minima |d| of f_L): for beta >= 0.28 all sizes sit at |d| = 0.00 +- 0.02;
no point is plotted at beta = 0.30 itself, so the reading at 0.30 is |d|_min = 0.00 +- 0.02
(consistent with the single well of Fig. 3). At beta = 0.15: |d| = 0.76 +- 0.01.

**[AHR] Eq. (3.4)** (text, p. 795): m(z) = 0.387 - 0.175 z at beta_crit (no free parameter).
**[AHR] Fig. 10 / text p. 797**: mean-field m = 0.44 at beta = 0.26.
**[AHR] Fig. 14**: transition line beta_c(alpha = 1) = 0.27 +- 0.01 (caption context only).

**[EFGM] Figs. 2b-5b** (N = 256, Monte Carlo, bulk i ~ 64..192, band centre +- half band):
- Fig. 2b, beta = 2: rho1 and rho2 drawn on top of each other, band 0.453..0.502, so
  rho1 = rho2 = 0.48 +- 0.025; holes 0.032 +- 0.012.
- Fig. 3b, beta = 0.4: rho1 and rho2 in one band 0.254..0.293, rho1 = rho2 = 0.273 +- 0.020;
  holes 0.456 +- 0.015.
- Fig. 4b, beta = 0.3: rho_maj = 0.251 +- 0.017, rho_min = 0.196 +- 0.017, holes 0.546 +- 0.015.
- Fig. 5b, beta = 0.1: rho_maj = 0.881 +- 0.018; minority and holes in one band 0.020..0.054
  (0.037 +- 0.02 each; they cannot be separated, and 0.881 + 2 x 0.037 = 0.955 shows the band
  reading is uncertain at the +-0.03 level).

**[EFGM-L] Fig. 4**: log10 tau readings of Part E.3 (+-0.05), taken over unchanged.
"""


# ---- reporting --------------------------------------------------------------------------------

ACCEPTED = {   # user decisions on single FAIL rows: the verdict stays, the note is appended
    ("L6", "alpha2 = 0, N = 50: rho1(i) vs exact, T^2"):
        "accepted by the user (2026-11-29) as a lower-tail chance result",
    ("L6", "alpha2 = 0, N = 400: rho1(i) vs exact, T^2 on 30 site groups (sites 1-5, 20 groups of "
           "the interior, sites N-4..N) [seeds 805130-805134, first set]"):
        "kept as measured; by the user's rule (2026-11-29) a fluctuation: the 10 new seeds "
        "805140-805149 agree with exact and the pooled 15 seeds pass",
    ("L8", "entry J = alpha [1 - rho1 - rho2](boundary), R6 beta1 N = 400 seed 805030"):
        "accepted by the user (2026-11-29) as chance (chi^2 56.3/60 over all R6 runs)",
}


def report(tid, what, expected, measured, verdict):
    """verdict: True / False / 'report' / 'not tested' / other string."""
    v = {True: "pass", False: "FAIL"}.get(verdict, verdict)
    for (t, w), note in ACCEPTED.items():
        if t == tid and what.startswith(w) and v == "FAIL":
            measured = f"{measured}; {note}"
    RESULTS.append((tid, what, expected, measured, v))
    print(f"[{v:>10}] {tid} {what}: {measured}")


def check_z(tid, what, value, err, ref):
    z = (value - ref) / err
    report(tid, what, f"{ref:.12g} within 3 sigma", f"{value:.10g} +- {err:.2g} (z = {z:+.2f})",
           abs(z) < 3)
    return z


def chi2_verdict(z, constraints=0, zmax=4.0):
    z = np.asarray(z, float)
    z = z[np.isfinite(z)]
    dof = z.size - constraints
    c = float(np.sum(z ** 2))
    lo, hi = chi2.ppf([P_LO, P_HI], dof)
    nbad = int(np.sum(np.abs(z) > zmax))
    ok = lo <= c <= hi and nbad == 0
    return ok, f"chi2 = {c:.1f}, dof = {dof}, interval [{lo:.1f}, {hi:.1f}], abs(z) > {zmax:g}: {nbad}"


def zmax_t(dof):
    """Outlier limit for z whose sigma comes from dof + 1 samples: the t(dof) value with the
    Gaussian 4-sigma tail (t(19) = 5.10, the stage rule; t(39) = 4.48; t(99) = 4.18)."""
    return float(t_dist.ppf(norm.cdf(4.0), dof))


def hotelling(X, mu):
    """One-sample Hotelling T^2 of the B x p sample X against mu (as stage 6):
    (F, p-value, (lo, hi) two-sided 99.73 % of F(p, B - p), per-component z)."""
    B, p = X.shape
    d = X.mean(axis=0) - mu
    S = np.cov(X, rowvar=False)
    T2 = B * d @ np.linalg.solve(S, d)
    F = (B - p) * T2 / (p * (B - 1))
    z = d / np.sqrt(np.diag(S) / B)
    return F, float(f_dist.sf(F, p, B - p)), f_dist.ppf([P_LO, P_HI], p, B - p), z


def t2_report(tid, what, X, mu, extra=""):
    """T^2 gate (two-sided 99.73 % of F) plus the outlier limit zmax_t(B - 1)."""
    X = np.asarray(X, float)
    B, p = X.shape
    if B <= p:
        report(tid, what, f"T^2 needs B > p = {p}", f"B = {B}", "not tested")
        return None
    F, pv, (lo, hi), z = hotelling(X, mu)
    zm = zmax_t(B - 1)
    nbad = int(np.sum(np.abs(z) > zm))
    ok = bool(lo <= F <= hi and nbad == 0)
    report(tid, what, f"T^2: F({p},{B - p}) in two-sided 99.73 %; no abs(z) > {zm:.2f}",
           f"F = {F:.3f} in [{lo:.3f}, {hi:.3f}]? p = {pv:.3f}; abs(z) > {zm:.2f}: {nbad}; "
           f"max abs(z) = {np.max(np.abs(z)):.2f}{extra}", ok)
    return ok


FRESH = False    # True on a run of every test: the report is rewritten, old rows dropped


def write_report():
    """Merge this invocation's rows into REPORT (key = test id + what). Title, row prefix and
    script names come from module constants and __file__ (stage-neutral refactor 2026-11-30,
    output byte-identical), so that a verbatim copy works in a later stage."""
    old = {}
    if os.path.exists(REPORT) and not FRESH:
        with open(REPORT) as f:
            for line in f:
                if line.startswith(ROW_PREFIX) and line.count("|") >= 6:
                    cells = [c.strip() for c in line.strip().strip("|").split("|")]
                    old[(cells[0], cells[1])] = cells
    for r in RESULTS:
        old[(r[0], r[1])] = list(r)
    key = lambda k: (int(re.sub(r"\D", "", k[0]) or 0), k[1])
    rows = [old[k] for k in sorted(old, key=key)]
    os.makedirs(L.DATA, exist_ok=True)
    with open(REPORT, "w", newline="\n") as f:
        f.write(f"# {REPORT_TITLE}\n\n")
        f.write(f"Written by {os.path.basename(__file__)} ({os.path.basename(L.__file__)} "
                f"{L.VERSION}); last update "
                f"{time.strftime('%Y-%m-%d %H:%M UTC', time.gmtime())}; "
                f"tasep2.c SHA-256 {L.sha256(L.TASEP2_C)}.\n\n")
        f.write(READINGS + "\n## Results\n\n")
        f.write("| test | what | expected | measured | verdict |\n|---|---|---|---|---|\n")
        for r in rows:
            f.write("| " + " | ".join(str(c).replace("|", "/") for c in r) + " |\n")
        n = {v: sum(1 for r in rows if r[4] == v) for v in ("pass", "FAIL")}
        f.write(f"\n{n['pass']} pass, {n['FAIL']} FAIL, {len(rows) - n['pass'] - n['FAIL']} "
                "reported / not tested.\n")


# =============================================================================
# F.1 Reuse integrity
# =============================================================================

L1_CASES = {"opts_N6": (6, 1.0, 1.0, 0.275, 0.275, 1e5, ("--cond", "--series", 100, "--profile-blocks", 16)),
            "all1_N40": (40, 1.0, 1.0, 0.265, 0.285, 1e5, ("--cond", "--init", "all1")),
            "alpha2_0_N200": (200, 1.0, 0.0, 0.275, 0.275, 2e4, ("--series", 50))}
B1_LOG = os.path.join(L.DATA, "L1_B1_mt_test.txt")


def l1_runs():
    runs = []
    for k, (N, a1, a2, b1, b2, T, opts) in L1_CASES.items():
        for tag, exe in (("teach", L.EXE), ("plain", L.EXE_PLAIN)):
            runs.append(L.Run("L", N, b1, 10.0, T, L.SEED0["L"] + 1, b2=b2, a1=a1, a2=a2,
                              opts=opts, exe=exe, name=f"L1_B18_{k}_{tag}"))
    return runs


def run_b1():
    """B1 on this machine's build; output kept in data/L1_B1_mt_test.txt."""
    mt = os.path.join(L.STAGE6, "..", "Mersenne Twister", "mt19937ar.out")
    r = subprocess.run([L.MT_TEST, mt], capture_output=True, text=True)
    os.makedirs(L.DATA, exist_ok=True)
    with open(B1_LOG, "w", newline="\n") as f:
        f.write(f"{L.build_line(L.MT_TEST)}\nexit code {r.returncode}\n"
                f"{(r.stdout + r.stderr).strip()}\n")        # mt_test reports on stderr


def test_L1():
    """Build from folder 6: B1 (mt_test against mt19937ar.out) and B18 (compact = teaching)."""
    if not L.NO_RUN:
        run_b1()
    with open(B1_LOG) as f:
        txt = f.read()
    report("L1", "B1: MT19937 vs mt19937ar.out (data/L1_B1_mt_test.txt)", "PASS, 0 differences",
           " / ".join(txt.strip().splitlines()[1:]), "exit code 0" in txt and "PASS" in txt)
    out = L.execute(l1_runs())
    bad = []
    for k in L1_CASES:
        a, b = out[f"L1_B18_{k}_teach"], out[f"L1_B18_{k}_plain"]
        strip = lambda o: {s: v for s, v in o.items() if s not in ("header", "path", "stats")}
        st = lambda o: [r for r in o["stats"][1] if not r[0].startswith(("cpu", "events_per"))]
        if strip(a) != strip(b) or st(a) != st(b):
            bad.append(k)
    report("L1", "B18: compact = teaching, 3 cases (cond+series+pblocks N=6; all1 asym N=40; "
           "alpha2=0 N=200)", "identical except CPU time", f"differing: {bad or 'none'}", not bad)


def git_index(root):
    """{path: blob sha1} from .git/index (format v2/v3), without needing git."""
    with open(os.path.join(root, ".git", "index"), "rb") as f:
        d = f.read()
    sig, ver, n = struct.unpack(">4sII", d[:12])
    assert sig == b"DIRC" and ver in (2, 3)
    pos, ents = 12, {}
    for _ in range(n):
        sha = d[pos + 40:pos + 60].hex()
        flags = struct.unpack(">H", d[pos + 60:pos + 62])[0]
        p = pos + 62 + (2 if ver >= 3 and flags & 0x4000 else 0)
        nl = flags & 0xFFF
        ents[d[p:p + nl].decode("utf-8")] = sha
        pos += ((p + nl + 1 - pos + 7) // 8) * 8
    return ents


def blob_sha1(path):
    with open(path, "rb") as f:
        s = f.read().replace(b"\r\n", b"\n")
    return hashlib.sha1(b"blob %d\0" % len(s) + s).hexdigest()


ROOT = os.path.normpath(os.path.join(L.HERE, ".."))


# Correction (2026-11-30, user): the stage-8 data were made by tasep2.c at the stage-8 commit;
# later stages change tasep2.c (stage 9 adds options, output bit-identical: its test D2), so L2
# and L42 compare the stage-8 run files with that commit, not with the working file.
STAGE8_COMMIT = "d9a4dfe"
FRESH_EACH_RUN = re.compile(r"^L4_N200_rep\d\.csv$")   # remade by every run of L4 (current build)


def stage8_source():
    """tasep2.c at the stage-8 commit, bytes as checked out (git show)."""
    return subprocess.run(["git", "show", f"{STAGE8_COMMIT}:6) Two-Species BKL Monte Carlo/tasep2.c"],
                          cwd=ROOT, capture_output=True, check=True).stdout


def test_L2():
    src = stage8_source()
    h8 = hashlib.sha256(src).hexdigest()
    report("L2", f"tasep2.c of the stage-8 data = git {STAGE8_COMMIT}:6)/tasep2.c (correction "
           "2026-11-30)", "SHA-256 recorded in the stage-8 run files", f"{h8[:16]}... "
           f"({len(src)} bytes)", len(src) > 0)
    files = glob.glob(os.path.join(L.DATA, "R*_N*.csv"))
    miss = []
    for p in files:
        with open(p) as f:
            head = f.read(400)
        if f"# tasep2_c_sha256 = {h8}" not in head:
            miss.append(os.path.basename(p))
    report("L2", f"SHA-256 of tasep2.c at {STAGE8_COMMIT} written into every stage-8 run file",
           h8[:16] + "...", f"{len(files) - len(miss)} of {len(files)} run files carry it", not miss)


def sections(o, skip=("header", "path", "stats")):
    return {k: v for k, v in o.items() if k not in skip}


L3_VARIANTS = {"plain": (), "cond": ("--cond",), "series": ("--series", 1000),
               "pblocks": ("--profile-blocks", 20),
               "all": ("--cond", "--series", 1000, "--profile-blocks", 20)}


def l3_runs():
    return [L.Run("L", 100, 0.275, 1e3, 1e5, L.SEED0["L"] + 3, opts=v, name=f"L3_N100_{k}")
            for k, v in L3_VARIANTS.items()]


def test_L3():
    variants = L3_VARIANTS
    out = L.execute(l3_runs())
    ref = out["L3_N100_plain"]
    same = [k for k in variants if out[f"L3_N100_{k}"]["p_joint"] == ref["p_joint"]
            and out[f"L3_N100_{k}"]["current"] == ref["current"]
            and out[f"L3_N100_{k}"]["profile"] == ref["profile"]]
    report("L3", "flags change nothing (N = 100; --cond, --series, --profile-blocks, all)",
           "[p_joint], [current], [profile] bit-identical",
           f"identical: {len(same)} of {len(variants)}", len(same) == len(variants))


def l4_runs():
    return [L.Run("L", 200, 0.275, 1e3, 2e5, L.SEED0["L"] + 4, opts=("--cond", "--series", 1000),
                  name=f"L4_N200_rep{k}") for k in (1, 2)]


def fresh_l4():
    """Reproducibility needs two NEW runs: delete and rerun (run mode only)."""
    for r in l4_runs():
        if os.path.exists(r.path):
            os.remove(r.path)
    L.execute(l4_runs())


L4_REF = None      # --l4-ref DIR: copies (outside the repository) of the first-made R6 files


def test_L4_r6():
    """User, 2026-11-29: the reruns of seeds 805130..805134 must reproduce the first files
    bit-identically apart from CPU time (same criterion as L4)."""
    st = lambda o: [r for r in o["stats"][1] if not r[0].startswith(("cpu", "events_per"))]
    hd = lambda o: {k: v for k, v in o["header"].items() if k not in ("command",)}
    for r in L.r6_first400():
        ref = os.path.join(L4_REF, r.name + ".csv")
        a, b = L.read_output(ref), L.read_output(r.path)
        ok = sections(a) == sections(b) and st(a) == st(b) and hd(a) == hd(b)
        report("L4", f"rerun of {r.name} vs the first file", "bit-identical apart from CPU time",
               "identical" if ok else "DIFFERENT", ok)


def test_L4():
    if not L.NO_RUN:
        fresh_l4()
    out = L.execute(l4_runs())
    a, b = out["L4_N200_rep1"], out["L4_N200_rep2"]
    st = lambda o: [r for r in o["stats"][1] if not r[0].startswith(("cpu", "events_per"))]
    hd = lambda o: {k: v for k, v in o["header"].items() if k not in ("command",)}
    ok = sections(a) == sections(b) and st(a) == st(b) and hd(a) == hd(b)
    report("L4", "same seed twice, N = 200", "bit-identical apart from CPU time",
           "identical" if ok else "DIFFERENT", ok)


# =============================================================================
# Identities on single runs: L9, L11, L18, L19 (and L7, L8)
# =============================================================================

def identities(o, tag, which=("L9", "L18")):
    N = int(L.hval(o, "N"))
    p, _ = L.p_matrix(o)
    if "L9" in which:
        rho1 = L.profile(o)[0]
        n1 = np.arange(N + 1) @ p.sum(1)
        rel = abs(n1 - rho1.sum()) / rho1.sum()
        report("L9", f"sum n1 p(n1,n2) = sum_i rho1(i), {tag}", "relative 1e-12", f"{rel:.1e}",
               rel < 1e-12)
    if "L18" in which:
        reach = np.add.outer(np.arange(N + 1), np.arange(N + 1)) <= N
        s, out_mass = p.sum(), p[~reach].sum()
        report("L18", f"sum p = 1, p = 0 beyond n1+n2 = N, {tag}", "round-off",
               f"|sum - 1| = {abs(s - 1):.1e}, mass outside = {out_mass:.1e}",
               abs(s - 1) < 1e-12 and out_mass == 0)


def sum_rule(o, tag):
    cp = L.cond_profiles(o)
    worst = max(abs(r.sum() - n1) / n1 for n1, (r, e) in cp.items())
    report("L11", f"sum_i rho_n1(i) = n1, every n1 ({len(cp)} curves), {tag}", "relative 1e-12",
           f"max {worst:.1e}", worst < 1e-12)


def exit_entry(o, tag):
    """L7, L8 with the martingale error: counts - int beta [tau_N = 1] dt has variance
    E int beta [tau_N = 1] dt, so sigma(J - beta rho) = sqrt(beta rho / T) exactly."""
    N, T = int(L.hval(o, "N")), L.hval(o, "T")
    a1, a2, b1, b2 = (L.hval(o, k) for k in ("alpha1", "alpha2", "beta1", "beta2"))
    r1, _, r2, _ = L.profile(o)
    z = []
    for J, rate, dens in ((quantity(o, "J1_exit"), b1, r1[N - 1]), (quantity(o, "J2_exit"), b2, r2[0])):
        if rate * dens > 0:
            z.append((J - rate * dens) / math.sqrt(rate * dens / T))
    report("L7", f"exit J = beta rho(boundary), {tag}", "3 sigma each (martingale sigma)",
           "z = " + ", ".join(f"{x:+.2f}" for x in z), all(abs(x) < 3 for x in z))
    z = []
    for J, rate, hole in ((quantity(o, "J1_entry"), a1, 1 - r1[0] - r2[0]),
                          (quantity(o, "J2_entry"), a2, 1 - r1[N - 1] - r2[N - 1])):
        if rate * hole > 0:
            z.append((J - rate * hole) / math.sqrt(rate * hole / T))
    report("L8", f"entry J = alpha [1 - rho1 - rho2](boundary), {tag}", "3 sigma each",
           "z = " + ", ".join(f"{x:+.2f}" for x in z), all(abs(x) < 3 for x in z))


def quantity(o, name):
    return L.quantity(o, name)[0]


def test_quick_identities():
    out = L.execute(l4_runs()[:1])
    o = out["L4_N200_rep1"]
    identities(o, "L4 run N = 200")
    sum_rule(o, "L4 run N = 200")
    p, _ = L.p_matrix(o)
    for mass in (0.75, 0.25):
        for sm in (0.0, 1.5):
            _, m = L.hpd_region(p, mass, smooth=sm)
            report("L19", f"HPD mass {mass:.0%}, selection on p{' smoothed 1.5' if sm else ''}, "
                   "L4 run N = 200", "within 1 % of target", f"{m:.4f}", abs(m - mass) < 0.01)


# =============================================================================
# F.8 Bookkeeping
# =============================================================================

REQUIRED_HEADER = ["N", "alpha1", "alpha2", "beta1", "beta2", "delta", "gamma1", "gamma2",
                   "t_warm", "T", "seed", "init", "program", "compile_flags", "driver", "build"]


def test_L42():
    files = sorted(p for pat in ("R*_N*.csv", "L2[34]_N*.csv")
                   for p in glob.glob(os.path.join(L.DATA, pat)) if not p.endswith("_ensemble.csv"))       # derived files: checked below
    bad = []
    for p in files:
        hd = header_only(p)
        miss = [k for k in REQUIRED_HEADER if k not in hd]
        if miss:
            bad.append((os.path.basename(p), miss))
    report("L42", "run-file headers: N, 7 rates, t_warm, T, seed, init, version, flags, driver, "
           "build", "all present", f"{len(files) - len(bad)} of {len(files)} complete"
           + (f"; first bad {bad[0]}" if bad else ""), bool(files) and not bad)
    for p in sorted(glob.glob(os.path.join(L.DATA, "R5_*_ensemble.csv"))):
        hd = header_only(p)
        miss = [k for k in ("driver", "tasep2_c_sha256", "build", "run_args of the first run") if k not in hd]
        report("L42", f"ensemble header {os.path.basename(p)}: driver, source hash, build, run args",
               "present", f"missing: {miss or 'none'}", not miss)
    builds, fresh = {}, []
    for p in glob.glob(os.path.join(L.DATA, "*.csv")):
        if os.path.basename(p).startswith(("TL", "VL")):   # derived products (fig_largeN.py)
            continue
        if FRESH_EACH_RUN.match(os.path.basename(p)):       # L4: made by the current build
            fresh.append(p)
            continue
        b = header_only(p).get("build", "none")
        b = re.sub(r"exe_sha256 (\w{12})\w*", r"exe_sha256 \1...", b)
        builds.setdefault(b, 0)
        builds[b] += 1
    report("L42", "binary that made the stage-8 run files (user rule: PC build of folder-6 "
           "build.bat; the stage-8 build, correction 2026-11-30)",
           "one PC build (Windows) for all files", "; ".join(f"{n} files: {b}" for b, n in builds.items()),
           len(builds) <= 2 and all(b.startswith(("tasep2.exe", "tasep2_plain.exe")) and "Windows" in b
                                    for b in builds))
    now = {L.sha256(L.EXE)} | ({L.sha256(L.EXE_PLAIN)} if os.path.exists(L.EXE_PLAIN) else set())
    bad = [os.path.basename(p) for p in fresh
           if not any(f"exe_sha256 {s}" in header_only(p).get("build", "") for s in now)]
    report("L42", "L4 reproducibility files (remade by every run): current folder-6 build",
           "current build", f"{len(fresh) - len(bad)} of {len(fresh)}", bool(fresh) and not bad)


def header_only(path):
    hd = {}
    with open(path) as f:
        for line in f:
            if not line.startswith("#") or line.startswith("# ["):
                break
            s = line[2:].rstrip("\n")
            for sep in (" = ", ": "):
                if sep in s:
                    k, v = s.split(sep, 1)
                    hd.setdefault(k.strip(), v)
                    break
    return hd


def test_L43():
    path = os.path.join(L.DATA, "fig_summary_largeN.txt")
    if not os.path.exists(path):
        report("L43", "captions regenerated by fig_largeN.py", "identical after regeneration",
               "fig_summary_largeN.txt not written yet (step 7)", "not tested")
        return
    with open(path) as f:
        before = f.read()
    subprocess.run([sys.executable, os.path.join(L.HERE, "fig_largeN.py"), "--captions"], check=True)
    with open(path) as f:
        after = f.read()
    report("L43", "captions regenerated by fig_largeN.py", "identical", "identical"
           if before == after else "DIFFERENT", before == after)


BAD_NAME = re.compile(r"(_v\d|_new|_old|copy|\(1\)|final)", re.I)


L45_FIGS = ("TL1_kmc_p_n1n2_N200_YYfig1.png", "TL2_kmc_shock_profiles_N100_YYfig2.png",
            "TL4_kmc_exact_flip_time_vs_N_b0.15.png")


def test_L45():
    """Plain-code identity: '-- Plain Codes/fig_2species.py tl1 tl2 tl4' redraws the figures of
    fig_largeN.py pixel-identical (metadata-only differences allowed). Run fig_largeN.py first;
    the plain script overwrites the same files in place."""
    import matplotlib.image as mpimg
    plain = os.path.join(L.HERE, "..", "-- Plain Codes", "fig_2species.py")
    paths = [os.path.join(L.HERE, "figures", f) for f in L45_FIGS]
    if not os.path.exists(plain) or not all(os.path.exists(p) for p in paths):
        report("L45", "plain-code identity TL1, TL2, TL4", "pixel-identical",
               "fig_2species.py or a figure missing", "not tested")
        return
    before = [(mpimg.imread(p), hashlib.sha256(open(p, "rb").read()).hexdigest()) for p in paths]
    subprocess.run([sys.executable, plain, "tl1", "tl2", "tl4"], check=True,
                   stdout=subprocess.DEVNULL)
    for f, p, (img, h) in zip(L45_FIGS, paths, before):
        new = mpimg.imread(p)
        same_px = img.shape == new.shape and bool(np.all(img == new))
        same_b = hashlib.sha256(open(p, "rb").read()).hexdigest() == h
        report("L45", f"plain-code identity: {f}", "pixel-identical (bytes may differ in metadata)",
               ("byte-identical" if same_b else "pixel-identical, bytes differ") if same_px
               else "PIXELS DIFFER", same_px)


STAGE8 = "8) Two Species Large N/"
RAW = re.compile(r"^data/(R\d+_N|L\d+_)")    # raw run outputs (untracked, Part H): unique by seed


def test_L44():
    """Correction (2026-11-29): duplicate content inside folder 8, and any file elsewhere identical
    to a folder-8 file. The '-- Plain Codes/txt/' copies (project rules section 5) are excluded;
    other identical groups elsewhere are listed as pre-existing (report)."""
    found = []
    for dirpath, _, names in os.walk(L.HERE):
        for n in names:
            if n in ("tasep2.c",) or n.endswith((".exe", ".o")) or BAD_NAME.search(n):
                found.append(os.path.relpath(os.path.join(dirpath, n), L.HERE))
    report("L44", "folder 8: no tasep2.c / *.exe / *.o / _v2, _new, _old, copy, (1), final",
           "none", f"{found or 'none'}", not found)
    pngs = glob.glob(os.path.join(L.HERE, "figures", "*.png"))
    stems = [re.match(r"([A-Z]+\d+)_", os.path.basename(p)) for p in pngs]
    names = [s.group(1) + ("_report" if p.endswith("_report.png") else "") for s, p in zip(stems, pngs) if s]
    dup = sorted({n for n in names if names.count(n) > 1})
    report("L44", "one PNG per figure name in figures/", "no duplicates",
           f"{len(pngs)} PNGs, duplicates: {dup or 'none'}", not dup)
    # (1) folder 8 on disk (raw run outputs excluded: untracked, named by seed) + its tracked files
    here = {}
    for dirpath, dirs, names in os.walk(L.HERE):
        dirs[:] = [d for d in dirs if d != "__pycache__"]
        for n in names:
            rel = os.path.relpath(os.path.join(dirpath, n), L.HERE).replace(os.sep, "/")
            if not RAW.match(rel):
                here[STAGE8 + rel] = blob_sha1(os.path.join(dirpath, n))
    try:
        idx = git_index(ROOT)
    except (OSError, AssertionError) as e:
        report("L44", "identical content (folder 8 / elsewhere)", "none", f"index unreadable: {e}",
               "not tested")
        return
    for path, sha in idx.items():
        if path.startswith(STAGE8):
            here.setdefault(path, sha)
    by = {}
    for path, sha in here.items():
        by.setdefault(sha, set()).add(path)
    inside = sorted(sorted(v) for v in by.values() if len(v) > 1)
    report("L44", f"(1) identical content inside folder 8 ({len(here)} files: on disk without raw "
           "run outputs, plus tracked)", "none", f"{inside or 'none'}", not inside)
    # (2) tracked files elsewhere (txt copies excluded) identical to a folder-8 file
    sha8 = {sha: v for sha, v in by.items()}
    other = {p: h for p, h in idx.items() if not p.startswith(STAGE8)}
    clash = sorted((p, sorted(sha8[h])) for p, h in other.items()
                   if h in sha8 and not p.startswith("-- Plain Codes/txt/"))
    report("L44", f"(2) tracked file outside folder 8 identical to a folder-8 file ({len(other)} "
           "tracked outside; '-- Plain Codes/txt/' copies excluded, project rules section 5)", "none",
           f"{clash or 'none'}", not clash)
    groups = {}
    for p, h in other.items():
        if not p.startswith("-- Plain Codes/txt/"):
            groups.setdefault(h, []).append(p)
    pre = sorted(sorted(v) for v in groups.values() if len(v) > 1)
    report("L44", "pre-existing identical tracked files outside folder 8 (not deleted or moved)",
           "report", f"{pre or 'none'}", "report")


# =============================================================================
# F.2 Exact anchors at large N (R6): L5-L10
# =============================================================================

def r6_groups():
    out = L.execute(L.r6_runs())
    g = {}
    for r in L.r6_runs():
        key = ("beta1" if r.b1 == 1.0 else "alpha2_0", r.N)
        g.setdefault(key, []).append(out[r.name])
    return g


def test_L5():
    g = r6_groups()
    zs = []
    for N in (50, 100, 200, 400):
        outs = g[("beta1", N)]
        Jex = (N + 1) / (2 * (2 * N + 1))
        for sp in ("J1_exit", "J2_exit"):
            m, eb, es = L.pooled_scalar(outs, sp)
            zs.append(check_z("L5", f"beta = 1, N = {N}, {sp[:2]} (5 seeds; seed-scatter error "
                              f"{es:.2g})", m, eb, Jex))
    ok, txt = chi2_verdict(zs, zmax=Z_MAX_BLOCK)
    report("L5", "beta = 1: chi2 over the 8 currents", "99.73 % interval", txt, ok)


def block_profiles(outs):
    """All equal-time block profiles of the runs stacked: (rho1, rho2), each (S * 20) x N."""
    pb = [L.profile_blocks(o) for o in outs]
    return np.vstack([x[0] for x in pb]), np.vstack([x[1] for x in pb])


def global_mode(tid, what, X_blocks, per_seed, ref):
    """Mean density over i = N/4..3N/4 vs ref: block error (all blocks) tested, seed error shown."""
    v = X_blocks.mean(1)
    m, eb = v.mean(), v.std(ddof=1) / math.sqrt(v.size)
    es = np.std(per_seed, ddof=1) / math.sqrt(len(per_seed))
    return check_z(tid, f"{what} (block error, {v.size} blocks; seed-scatter error {es:.2g}, "
                   f"z = {(np.mean(per_seed) - ref) / es:+.2f})", m, eb, ref)


def test_L6():
    """Correction (2026-11-29): profile by T^2 on 30 site groups (5 + 20 + 5) over the
    20 x 5 block profiles, and the global density mode over i = N/4..3N/4 separately."""
    g = r6_groups()
    t1 = L.exact1()
    for N in (50, 100, 200, 400):
        outs = g[("alpha2_0", N)]
        Jex = float(t1.current(N, 1.0, 0.275))
        m, eb, es = L.pooled_scalar(outs, "J1_exit")
        check_z("L6", f"alpha2 = 0, N = {N}: J1 vs Derrida (seed-scatter error {es:.2g})", m, eb, Jex)
        if N in (50, 200, 400):
            rex = np.asarray(t1.density_profile(N, 1.0, 0.275), float)
            gr, sl = L.site_groups(N), L.bulk_slice(N)
            sets = [("", outs)]
            if N == 400:       # user, 2026-11-29: first 5 seeds, 10 new seeds, then all 15 pooled
                sd = lambda o: int(L.hval(o, "seed"))
                sets = [(" [seeds 805130-805134, first set]", [o for o in outs if sd(o) < 805140]),
                        (" [seeds 805140-805149, new set]", [o for o in outs if sd(o) >= 805140]),
                        (f" [all {len(outs)} seeds pooled]", outs)]
            for lab, oo in sets:
                X, _ = block_profiles(oo)
                if lab:
                    mm, ebb, ess = L.pooled_scalar(oo, "J1_exit")
                    check_z("L6", f"alpha2 = 0, N = {N}: J1 vs Derrida{lab} (seed-scatter error "
                            f"{ess:.2g})", mm, ebb, Jex)
                t2_report("L6", f"alpha2 = 0, N = {N}: rho1(i) vs exact, T^2 on {len(gr)} site groups "
                          f"(sites 1-5, 20 groups of the interior, sites N-4..N){lab}",
                          L.bin_profile(X, gr), L.bin_profile(rex, gr))
                global_mode("L6", f"alpha2 = 0, N = {N}: global mode, mean rho1 over i = {N // 4}.."
                            f"{3 * N // 4} vs exact {rex[sl].mean():.9f}{lab}", X[:, sl],
                            [L.profile(o)[0][sl].mean() for o in oo], rex[sl].mean())
                if lab.startswith(" [seeds 805130"):
                    i = 396
                    v = X[:, i]
                    zz = (v.mean() - rex[i]) / (v.std(ddof=1) / math.sqrt(v.size))
                    report("L6", f"alpha2 = 0, N = 400: site 397 alone{lab}", "report (kept as is)",
                           f"rho1 - exact = {v.mean() - rex[i]:+.2e}, z = {zz:+.2f} (block error)",
                           "report")
        n2 = [quantity(o, "n2_mean") for o in outs]
        ev = [quantity(o, "J2_exit") + quantity(o, "J2_entry") for o in outs]
        report("L6", f"alpha2 = 0, N = {N}: no species-2 event, n2 = 0", "exact zero",
               f"max n2 = {max(n2)}, max J2 counts = {max(ev)}", max(n2) == 0 and max(ev) == 0)


def test_warm():
    """Warm-up doubling at N = 400 ([K2S] Part E; user 2026-11-29): t_warm = 1e4, 2e4, 4e4,
    5 seeds each. Rows under L6 (alpha2 = 0) and L5 (beta = 1). An under-relaxed start from
    empty would show as a density deficit and current excess that shrink with t_warm."""
    main = r6_groups()
    wr = L.r6_runs(warm=True)
    wo = L.execute(wr)
    t1 = L.exact1()
    N, sl = 400, L.bulk_slice(400)
    rex = np.asarray(t1.density_profile(N, 1.0, 0.275), float)
    for sysname, tid, key in (("alpha2 = 0", "L6", "alpha2_0"), ("beta = 1", "L5", "beta1")):
        res = {}
        for tw in L.R6_WARM:
            outs = [o for o in main[(key, N)] if L.hval(o, "seed") < 805140] if tw == L.R6_WARM[0] else [
                wo[r.name] for r in wr if r.t_warm == tw and (r.a2 == 0.0) == (key == "alpha2_0")]
            J = [L.pooled_scalar(outs, sp) for sp in (("J1_exit",) if key == "alpha2_0"
                                                       else ("J1_exit", "J2_exit"))]
            X1, X2 = block_profiles(outs)
            dens = (X1 if key == "alpha2_0" else X1 + X2)[:, sl].mean(1)
            res[tw] = (np.mean([j[0] for j in J]), math.sqrt(sum(j[1] ** 2 for j in J)) / len(J),
                       dens.mean(), dens.std(ddof=1) / math.sqrt(dens.size), len(outs))
            Jex = (float(t1.current(N, 1.0, 0.275)) if key == "alpha2_0"
                         else (N + 1) / (2 * (2 * N + 1)))
            jl = "J1" if key == "alpha2_0" else "(J1 + J2)/2"
            check_z(tid, f"warm-up doubling, {sysname}, N = 400, t_warm = {tw:g}: {jl} vs exact "
                    f"({len(outs)} seeds)", res[tw][0], res[tw][1], Jex)
            if key == "alpha2_0":
                check_z(tid, f"warm-up doubling, {sysname}, N = 400, t_warm = {tw:g}: mean rho1 over "
                        "i = 100..300 vs exact", res[tw][2], res[tw][3], rex[sl].mean())
        for a, b in ((1e4, 2e4), (1e4, 4e4), (2e4, 4e4)):
            zj = (res[a][0] - res[b][0]) / math.hypot(res[a][1], res[b][1])
            zd = (res[a][2] - res[b][2]) / math.hypot(res[a][3], res[b][3])
            report(tid, f"warm-up doubling, {sysname}, N = 400: t_warm {a:g} minus {b:g}",
                   "3 sigma each (independent seeds)",
                   f"current z = {zj:+.2f}; bulk density "
                   f"({'rho1' if key == 'alpha2_0' else 'rho1 + rho2'}) diff = "
                   f"{res[a][2] - res[b][2]:+.2e}, z = {zd:+.2f}", abs(zj) < 3 and abs(zd) < 3)


def test_L7_L8():
    g = r6_groups()
    n0 = len(RESULTS)
    for key, outs in sorted(g.items()):
        for o in outs:
            exit_entry(o, f"R6 {key[0]} N = {key[1]} seed {L.hval(o, 'seed'):.0f}")
    for tid in ("L7", "L8"):
        z = [float(x) for r in RESULTS[n0:] if r[0] == tid
             for x in r[3].split(";")[0].replace("z = ", "").split(", ")]   # drop an ACCEPTED note
        ok, txt = chi2_verdict(z)
        report(tid, f"all R6 runs together ({len(z)} z values; per-run 3 sigma rows above)",
               "report: chi2 and number beyond 3 sigma (expected 0.27 %)",
               f"{txt}; beyond 3: {sum(abs(x) > 3 for x in z)} (expected {0.0027 * len(z):.2f})",
               "report")


def test_L9_L18_R6():
    g = r6_groups()
    for key, outs in sorted(g.items()):
        for o in outs:
            identities(o, f"R6 {key[0]} N = {key[1]} seed {L.hval(o, 'seed'):.0f}")


def rms_sym(P, E, w, keep):
    """rms over cell pairs of z = (p_ab - p_ba) / sigma for seed matrices pooled with weights w."""
    W = w.sum()
    p = np.tensordot(w, P, 1) / W
    e = np.sqrt(np.tensordot(w ** 2, E ** 2, 1)) / W
    a, b = keep
    s = np.hypot(e[a, b], e[b, a])
    ok = s > 0
    return float(np.sqrt(np.mean(((p[a, b] - p[b, a])[ok] / s[ok]) ** 2)))


def test_L10(n_boot=2000):
    """Correction (2026-11-29): profile symmetry by T^2 on 30 site groups plus its global mode;
    p-symmetry rms z judged against the bootstrap-over-seeds spread of rms z (correlated cells
    widen the spread, not the mean); the old fixed tolerance is reported beside it."""
    g = r6_groups()
    rng = np.random.default_rng(20261129)
    for N in (50, 100, 200, 400):
        outs = g[("beta1", N)]
        z = []
        for o in outs:
            j1, e1 = L.quantity(o, "J1_exit")
            j2, e2 = L.quantity(o, "J2_exit")
            z.append((j1 - j2) / math.hypot(e1, e2))
        ok, txt = chi2_verdict(z, zmax=Z_MAX_BLOCK)
        report("L10", f"beta = 1, N = {N}: J1 = J2 per seed", "chi2 over 5 seeds", txt, ok)
        X1, X2 = block_profiles(outs)
        D = X2 - X1[:, ::-1]
        gr = L.site_groups(N)
        t2_report("L10", f"beta = 1, N = {N}: rho2(i) - rho1(N+1-i) = 0, T^2 on {len(gr)} site groups",
                  L.bin_profile(D, gr), np.zeros(len(gr)))
        sl = L.bulk_slice(N)
        global_mode("L10", f"beta = 1, N = {N}: global mode of rho2(i) - rho1(N+1-i), mean over "
                    f"i = {N // 4}..{3 * N // 4}, vs 0", D[:, sl],
                    [(L.profile(o)[2] - L.profile(o)[0][::-1])[sl].mean() for o in outs], 0.0)
        PE = [L.p_matrix(o) for o in outs]
        P, E = np.array([x[0] for x in PE]), np.array([x[1] for x in PE])
        w = np.array([L.hval(o, "T") for o in outs])
        a, b = np.triu_indices(N + 1, 1)
        pp, ee = np.tensordot(w, P, 1) / w.sum(), np.sqrt(np.tensordot(w ** 2, E ** 2, 1)) / w.sum()
        sel = (a + b <= N) & ((ee[a, b] > 0) | (ee[b, a] > 0)) & (pp[a, b] + pp[b, a] > 0)
        keep = (a[sel], b[sel])
        rms = rms_sym(P, E, w, keep)
        per = [rms_sym(P[k:k + 1], E[k:k + 1], w[k:k + 1], keep) for k in range(len(outs))]
        S = len(outs)
        boot = np.array([rms_sym(P[i], E[i], w[i], keep)
                         for i in (rng.integers(0, S, S) for _ in range(n_boot))])
        sb = float(boot.std(ddof=1))
        report("L10", f"beta = 1, N = {N}: p(n1,n2) = p(n2,n1), rms z over {sel.sum()} pairs vs "
               f"1 +- 3 sigma_boot (bootstrap over the {S} seeds, {n_boot} resamples)",
               "abs(rms - 1) <= 3 sigma_boot",
               f"{rms:.3f}, sigma_boot = {sb:.3f} (z = {(rms - 1) / sb:+.2f}); per-seed rms "
               + ", ".join(f"{x:.3f}" for x in per), abs(rms - 1) <= 3 * sb)
        tol = 3 / math.sqrt(2 * sel.sum())
        report("L10", f"beta = 1, N = {N}: p(n1,n2) = p(n2,n1), rms z vs the former fixed tolerance "
               "1 +- 3/sqrt(2 pairs) (independent cells)", "report (replaced 2026-11-29)",
               f"{rms:.3f} vs 1 +- {tol:.3f}: {'inside' if abs(rms - 1) <= tol else 'outside'}",
               "report")


# =============================================================================
# F.3 / F.5 bridges to exact (R9): L12, L29
# =============================================================================

def r9_groups():
    out = L.execute(L.r9_runs())
    g = {}
    for r in L.r9_runs():
        g.setdefault((r.N, r.b1), []).append(out[r.name])
    return g


def test_L12():
    """Correction (2026-11-29): R9 = 40 seeds x T = 1.25e7; T^2 per n1 on the per-seed
    conditioned profiles with the full covariance. Site N is dropped (sum rule:
    sum_i rho_n1(i) = n1 makes the covariance singular), so p = N - 1."""
    for (N, b), outs in sorted(r9_groups().items()):
        cps = [L.cond_profiles(o) for o in outs]
        worst = max(abs(r.sum() - n1) / n1 for cp in cps for n1, (r, e) in cp.items())
        report("L11", f"sum_i rho_n1(i) = n1, every n1, R9 N = {N} beta = {b}, all {len(outs)} runs",
               "relative 1e-12", f"max {worst:.1e}", worst < 1e-12)
        ex = L.exact_cond(L.exact_static(N, b)["P"], N)
        nt = nf = 0
        for n1, (mu, pplus) in ex.items():
            if pplus < 1e-3:
                continue
            have = [cp[n1][0] for cp in cps if n1 in cp]
            if n1 == N:                    # lattice full of species 1: rho = 1 exactly
                dev = float(np.max(np.abs(np.array(have) - 1.0)))
                report("L12", f"N = {N}, beta = {b}, n1 = N: rho = 1 at every site, every seed",
                       "exact", f"max |rho - 1| = {dev:.1e}", dev < 1e-12)
                continue
            if len(have) < len(outs):
                report("L12", f"N = {N}, beta = {b}, n1 = {n1}", "every seed has the curve",
                       f"{len(have)} of {len(outs)} seeds", "not tested")
                continue
            ok = t2_report("L12", f"N = {N}, beta = {b}, n1 = {n1} (P+ = {pplus:.3g}): rho_n1(i) vs "
                           f"exact, T^2 over {len(outs)} seeds, sites 1..{N - 1}",
                           np.array(have)[:, :-1], mu[:-1])
            nt += 1
            nf += ok is False
        report("L12", f"N = {N}, beta = {b}: T^2 tests", "report: failures expected 0.27 % each",
               f"{nf} of {nt} outside (expected {0.0027 * nt:.2f})", "report")


def test_L29():
    """Correction (2026-11-29): T^2 over the 40 seeds on the parity-paired P_N (f_N = -(1/N) ln P
    is a function of it), full covariance; the block chi^2 (cells in quadrature) is a diagnostic."""
    for (N, b), outs in sorted(r9_groups().items()):
        pex = L.exact_static(N, b)["p_joint"]
        p, E, Es = L.pooled_p(outs)
        d, Pk = L.paired(L.p_of_m(p), N)
        _, _, eb = L.paired(L.p_of_m(p), N, L.p_of_m_err(E))
        X = np.array([L.paired(L.p_of_m(L.p_matrix(o)[0]), N)[1] for o in outs])
        _, Pex = L.paired(L.p_of_m(pex), N)
        cond = float(np.linalg.cond(np.cov(X, rowvar=False)))
        t2_report("L29", f"N = {N}, beta = {b}: f_N(d) vs exact on {d.size} parity-paired bins, "
                  f"T^2 over {len(outs)} seeds (full covariance)", X, Pex,
                  f"; covariance condition number {cond:.1e}")
        ok, txt = chi2_verdict((Pk - Pex) / eb, constraints=1)
        report("L29", f"N = {N}, beta = {b}: same, block errors with cells in quadrature "
               "(ignores cell covariance)", "diagnostic", txt, "report")
        fk, fe = L.free_energy(Pk, N), L.free_energy(Pex, N)
        report("L29", f"N = {N}, beta = {b}: max |f_KMC - f_exact|", "report",
               f"{np.nanmax(np.abs(fk - fe)):.2e}", "report")


# =============================================================================
# F.6 Flip time, small N (R4, R5): L33
# =============================================================================

def flip_small(Ns):
    """Estimator 1 per N from the R4 series (fig_largeN.flip_point, shared with TL4); also the
    run length and resolution (L36, L37)."""
    import fig_largeN as FG
    return {N: FG.flip_point(N) for N in Ns}


def ensemble(N):
    """Estimator 2 from the R5 ensemble file (made on the PC by largeN.py R5)."""
    import fig_largeN as FG
    if not L.NO_RUN:
        L.execute(L.r5_pending((N,)))
        L.write_r5_ensemble((N,))
    return FG.ens_point(N)


def test_L33(Ns=L.R4_SMALL):
    te = L.tau_exact()
    res = flip_small(Ns)
    for N in Ns:
        r = res[N]
        check_z("L33", f"N = {N}: tau_ACF (estimator 1; {r['S']} seeds x T = {r['T'] / te[N]:.0f} "
                f"tau_exact; {r['B']} blocks of 20 tau; {r['npts']} lags in window)",
                r["tau"], r["err"], te[N])
        Ttot = r["S"] * r["T"]
        report("L36", f"N = {N}: run length in measured tau (per seed / total), sign changes of m "
               "per seed", ">= 50 tau and >= 50 flips per run",
               f"{r['T'] / r['tau']:.0f} / {Ttot / r['tau']:.0f} tau; flips {min(r['sign_changes'])}.."
               f"{max(r['sign_changes'])}", r["T"] / r["tau"] >= 50 and min(r["sign_changes"]) >= 50)
        report("L37", f"N = {N}: series spacing T/K = tau_exact/{L.R4_SERIES_RES} vs measured tau",
               "T/K <= tau/20",
               f"T/K = {r['dt']:.4g} = tau/{r['tau'] / r['dt']:.1f}", r["dt"] <= r["tau"] / 20)
        dz = (r["tau2"] - r["tau"]) / r["err"]
        report("L35", f"N = {N}: fit window [0.3, 0.05] vs [0.2, 0.02], estimator 1",
               "change < 1 sigma", f"{r['tau']:.4g} vs {r['tau2']:.4g} ({dz:+.2f} sigma)",
               abs(dz) < 1)
    for N in Ns:
        tau, err, n, hd = ensemble(N)
        check_z("L33", f"N = {N}: tau_ens (estimator 2, {n} runs from all1, T = 5 tau_exact, "
                "bootstrap over runs)", tau, err, te[N])
        a, b = res[N]["tau"], res[N]["err"]
        z = (a - tau) / math.hypot(b, err)
        report("L33", f"N = {N}: tau_ACF vs tau_ens", "3 sigma", f"z = {z:+.2f}", abs(z) < 3)



_T4 = {}


def tl4():
    import fig_largeN as FG
    if "d" not in _T4:
        _T4["d"] = FG.tl4_data()
    return _T4["d"]


def test_TL4():
    """F.6 at N >= 20 (R4 large N, R5 at N = 40, 80): L34-L39. L33 (N <= 12) is test_L33."""
    import fig_largeN as FG
    d = tl4()
    pts, ens = d["pts"], d["ens"]
    large = [N for N in d["Ns"] if N not in d["exact"]]
    for N in large:
        r = pts[N]
        report("L36", f"N = {N}: run length in measured tau (per seed / total), telegraph flips per "
               f"seed (thresholds +-m*, m* = {r['mstar']:g} = half the arm tip |m| = {r['tip']})",
               ">= 50 tau and >= 50 flips per run",
               f"{r['T'] / r['tau']:.0f} / {r['S'] * r['T'] / r['tau']:.0f} tau; flips "
               f"{min(r['switches'])}..{max(r['switches'])} (sign changes of m "
               f"{min(r['sign_changes'])}..{max(r['sign_changes'])})",
               r["T"] / r["tau"] >= 50 and min(r["switches"]) >= 50)
        report("L36", f"N = {N}: error blocks of estimator 1 (20 tau_guess each, fixed before the runs)",
               ">= 10 blocks of >= 10 measured tau (D.4)",
               f"{r['B']} blocks of {r['blk_t'] / r['tau']:.1f} tau",
               r["B"] >= 10 and r["blk_t"] / r["tau"] >= 10)
        report("L37", f"N = {N}: series spacing T/K = tau_guess/{L.R4_SERIES_RES} vs measured tau",
               "T/K <= tau/20", f"T/K = {r['dt']:.4g} = tau/{r['tau'] / r['dt']:.1f}",
               r["dt"] <= r["tau"] / 20)
        dz = (r["tau2"] - r["tau"]) / r["err"]
        report("L35", f"N = {N}: fit window [0.3, 0.05] vs [0.2, 0.02], estimator 1",
               "change < 1 sigma", f"{r['tau']:.4g} vs {r['tau2']:.4g} ({dz:+.2f} sigma)", abs(dz) < 1)
        report("L39", f"N = {N}: tau_ACF (estimator 1; {r['S']} seeds x T = {r['T'] / r['tg']:.0f} "
               f"tau_guess; {r['B']} blocks; {r['npts']} lags in window)", "report",
               f"{r['tau']:.5g} +- {r['err']:.2g} ({100 * r['err'] / r['tau']:.1f} %)", "report")
    for N in L.R5_LARGE:
        r = pts[N]
        est = [("tau_ACF", r["tau"], r["err"]), ("tau_ens", *ens[N][:2]),
               ("tau_res/2", *r["res"][:2])]
        zs = [(a[0], b[0], (a[1] - b[1]) / math.hypot(a[2], b[2]))
              for k, a in enumerate(est) for b in est[k + 1:]]
        report("L34", f"N = {N}: three estimators ({ens[N][2]} R5 runs; {r['res'][2]} residences)",
               "3 sigma pairwise", "; ".join(f"{a[0]} {a[1]:.5g} +- {a[2]:.2g}" for a in est)
               + "; " + ", ".join(f"{a} vs {b}: z = {z:+.2f}" for a, b, z in zs),
               all(abs(z) < 3 for _, _, z in zs))
        q = 2 * r["res"][0] / r["tau"]
        qe = q * math.hypot(r["res"][1] / r["res"][0], r["err"] / r["tau"])
        report("L34", f"N = {N}: factor-2 trap, tau_res / tau_ACF", "2 within 3 sigma (4 if the 1/2 "
               "were forgotten in tau_res/2)", f"{q:.3f} +- {qe:.3f} "
               f"(z vs 2: {(q - 2) / qe:+.2f})", abs(q - 2) < 3 * qe)
    for N, src, v, e, ref in FG.l38_rows(d):
        if not np.isfinite(v):
            report("L38", f"N = {N}: log10 tau vs [EFGM-L] Fig. 4 ({ref:.2f})", "+-0.15",
                   f"R4 at N = {N} not run (scope, user 2026-11-29)", "not done (scope)")
            continue
        report("L38", f"N = {N}: log10 tau ({src}) vs [EFGM-L] Fig. 4 reading", "+-0.15",
               f"{v:.3f} +- {e:.3f} vs {ref:.2f} (diff {v - ref:+.3f})", abs(v - ref) <= 0.15)
    f_ = d["fit"]
    report("L39", f"weighted fit ln tau = a + b N, estimator 1, N = {', '.join(map(str, f_['N']))}",
           "report b", f"b = {f_['b']:.5f} +- {f_['b_err']:.5f}, a = {f_['a']:.3f} +- {f_['a_err']:.3f}, "
           f"chi2 = {f_['chi2']:.2f} / {f_['dof']}", "report")
    for key, what in (("stretch", f"N >= {FG.STRETCH_MIN_N}"), ("stretch_lo", "N = 20-80"),
                      ("stretch_hi", f"N >= {FG.FIT_MIN_N}")):
        y, lo, hi, c2, dof = d[key]
        edge = " (interval reaches the grid edge)" if min(lo, y) <= 0.2001 or hi >= 1.9999 else ""
        report("L39", f"stretched exponential ln tau = a + c N^y, {what}", "report y; [EFGM-L]: y "
               "drifts upward with N", f"y = {y:.3f} (1 sigma {lo:.3f}..{hi:.3f}){edge}, chi2 = "
               f"{c2:.2f} / {dof}", "report")


SCOPE = (("L27", "parity of P_N(m) (TL3, R3)"), ("L28", "[AHR] Fig. 3 / Fig. 4 (VL5, R3)"),
         ("L30", "barrier sampling (TL3, R3)"), ("L31", "size trend of f_N (TL3, R3)"),
         ("L32", "barrier vs flip time (optional; needs TL3)"),
         ("L40", "[EFGM] Figs. 2b-5b (VL2, R7)"), ("L41", "[AHR] Figs. 9-10 (VL3, R8)"))


def test_scope():
    """Rows for the parts the user left out of this stage (2026-11-29, STOP 2 item 9)."""
    for tid, what in SCOPE:
        report(tid, what, "-", "not run in stage 8 (user, 2026-11-29); also VL6-VL8, R10",
               "not done (scope)")

# =============================================================================
# F.3 / F.4: R1, R2, L23, L24 and the TL1 / TL2 analysis (functions shared with fig_largeN.py)
# =============================================================================

_TL = {}


def tl1(family="R1"):
    import fig_largeN as FG
    if family not in _TL:
        _TL[family] = FG.tl1_data(family)
    return _TL[family]


def tl2():
    import fig_largeN as FG
    if "R2" not in _TL:
        _TL["R2"] = FG.tl2_data()
    return _TL["R2"]


def seed_of(o):
    return int(L.hval(o, "seed"))


def test_R1R2_identities():
    """L7, L8, L9, L18 on every run of R1 and R2 (Part F: 'every run of R1-R3'); L11 on R2."""
    n0 = len(RESULTS)
    for d in tl1():
        for o in d["outs"]:
            tag = f"R1 ({d['letter']}) seed {seed_of(o)}"
            identities(o, tag)
            exit_entry(o, tag)
    for o in tl2()["outs"]:
        tag = f"R2 seed {seed_of(o)}"
        identities(o, tag)
        exit_entry(o, tag)
        sum_rule(o, tag)
    for tid in ("L7", "L8"):
        z = [float(x) for r in RESULTS[n0:] if r[0] == tid
             for x in r[3].split(";")[0].replace("z = ", "").split(", ")]
        ok, txt = chi2_verdict(z)
        report(tid, f"all R1 and R2 runs together ({len(z)} z values; per-run rows above)",
               "report (chi^2 in 99.73 % interval expected)", txt, "report")


# ---- TL2 (R2) -------------------------------------------------------------------------------------

def series_blocks(o, B=20):
    _, n1, n2 = L.series(o)
    k = n1.size // B
    return n1[:k * B].reshape(B, k), n2[:k * B].reshape(B, k)


def test_TL2():
    import fig_largeN as FG
    d = tl2()
    b = FG.R2_BETA
    report("L13", f"plateau rho_+ (sites 76-90, n1 = 45-60) vs 1 - beta = {1 - b:g}",
           "report the difference with sigma (seed scatter, 5 runs)",
           f"rho_+ = {d['rp']:.5f} +- {d['rp_err']:.5f}; difference {d['rp'] - (1 - b):+.5f} "
           f"(z = {(d['rp'] - (1 - b)) / d['rp_err']:+.2f})", "report")
    report("L13", f"plateau rho_- (sites 11-25, n1 = 45-60) vs beta = {b:g} (one-species picture)",
           "report the difference with sigma (seed scatter)",
           f"rho_- = {d['rm']:.5f} +- {d['rm_err']:.5f}; difference {d['rm'] - b:+.5f} "
           f"(z = {(d['rm'] - b) / d['rm_err']:+.2f})", "report")
    z = (d["slope"] - d["pred"]) / d["diff_err"]
    report("L14", "shock slope dx_s/dn1 (weighted fit n1 = 45-60) vs -1/(rho_+ - rho_-)",
           "report (user, 2026-11-29: the prediction assumes plateaus independent of the shock "
           "position; the entry-side plateau drifts with n1)",
           f"slope {d['slope']:.4f} +- {d['slope_seed_err']:.4f} (fit error {d['slope_fit_err']:.4f}) "
           f"vs {d['pred']:.4f} +- {d['pred_err']:.4f}; z = {z:+.2f}; entry plateau (sites 11-25) "
           f"{FG.entry_range(d, range(40, 56))} over n1 = 40-55, {FG.entry_range(d, FG.SLOPE_SET)} over "
           f"n1 = 45-60", "report")
    # diagnostic (not a redefinition): Part B windows overlap the shock for part of n1 = 45-60;
    # plateaus again from curves whose shock is >= 35 sites away from the window (n1 = 40-70)
    S = d["S"]
    left = [n for n in range(40, 71) if d["xs"].get(n, 0) - 25 >= 35]
    right = [n for n in range(40, 71) if 76 - d["xs"].get(n, 999) >= 35]
    per = []
    for o in d["outs"]:
        cp = L.cond_profiles(o)
        a_ = np.mean([cp[n][0][10:25].mean() for n in left])
        b_ = np.mean([cp[n][0][75:90].mean() for n in right])
        per.append((a_, b_, -1 / (b_ - a_)))
    per = np.array(per)
    cm = np.mean([d["cond"][n][0][10:25].mean() for n in left])
    cp_ = np.mean([d["cond"][n][0][75:90].mean() for n in right])
    pred = -1 / (cp_ - cm)
    se = per.std(axis=0, ddof=1) / math.sqrt(S)
    slopes = np.array([q["slope"] for q in d["per_seed"]])
    dz = (d["slope"] - pred) / (np.std(slopes - per[:, 2], ddof=1) / math.sqrt(S))
    report("L14", f"diagnostic: plateaus from curves whose shock is >= 35 sites from the window "
           f"(rho_- sites 11-25 over n1 = {min(left)}-{max(left)}, rho_+ sites 76-90 over n1 = "
           f"{min(right)}-{max(right)})", "report (the Part B windows contain the shock tail for "
           "part of n1 = 45-60; a changed definition needs approval)",
           f"rho_- = {cm:.5f} +- {se[0]:.5f}, rho_+ = {cp_:.5f} +- {se[1]:.5f}; -1/(rho_+ - rho_-) = "
           f"{pred:.4f} +- {se[2]:.4f} vs slope {d['slope']:.4f}: z = {dz:+.2f}; rho_+ - (1 - beta) = "
           f"{cp_ - (1 - b):+.5f}, rho_- - beta = {cm - b:+.5f}", "report")
    rows = FG.l15_rms(d)
    for lab, npts, r0, r1 in rows:
        report("L15", f"[YY] Fig. 2 curve labelled {lab} ({npts} points): rms(ours - published), "
               "label read as n1 / as n1 - 1", "report both", f"{r0:.4f} / {r1:.4f}", "report")
    better, m0, m1 = FG.l15_better(rows)
    worst = max(r[2 + better] for r in rows)
    lab = "n1 - 1" if better else "n1"
    report("L15", "better pairing of the published labels; every curve rms <= 0.01 for it",
           "rms <= 0.01 per curve (else stop and report)",
           f"label = {lab} (mean rms {m0:.4f} as n1, {m1:.4f} as n1 - 1); largest rms {worst:.4f}",
           worst <= 0.01)
    # L16: tail bins
    outs = d["outs"]
    blocks = [series_blocks(o) for o in outs]
    for n in FG.YY2_SET:
        hit = sum(int(np.any((a == n) & (a > b2))) for B1, B2 in blocks for a, b2 in zip(B1, B2))
        tot = sum(B1.shape[0] for B1, _ in blocks)
        m, eb, es, pp, ns = d["cond"][n]
        sl = L.bulk_slice(d["N"])
        rel_b, rel_s = float(np.max(eb[sl] / m[sl])), float(np.max(es[sl] / m[sl]))
        report("L16", f"n1 = {n}: blocks with time at n1 (n1 > n2; series samples, 20 blocks x "
               f"{len(outs)} runs); max relative error of rho in the bulk i = "
               f"{d['N'] // 4}..{3 * d['N'] // 4}", ">= 90 % of blocks; <= 2 % (block error)",
               f"{hit}/{tot} blocks; block {rel_b:.2%}, seed scatter {rel_s:.2%}; P_+ = {pp:.3g}",
               hit >= 0.9 * tot and rel_b <= 0.02)
    # L17: runs started all1 vs all2
    by_init = {L.hval(o, "seed"): o for o in outs}
    o1 = [o for o in outs if o["header"]["init"].startswith("all1")]
    o2 = [o for o in outs if o["header"]["init"].startswith("all2")]
    if not (o1 and o2):
        report("L17", "all1 vs all2 runs", "both present", "missing", "not tested")
        return
    c1, c2 = L.cond_profiles(o1[0]), L.cond_profiles(o2[0])
    groups = np.array_split(np.arange(d["N"]), 10)
    lo, hi = chi2.ppf([P_LO, P_HI], len(groups))
    for n in FG.YY2_SET:
        if n not in c1 or n not in c2:
            report("L17", f"n1 = {n}: all1 vs all2", "curve in both runs", "missing", "not tested")
            continue
        diff = c1[n][0] - c2[n][0]
        s = np.hypot(c1[n][1], c2[n][1])
        dg = np.array([diff[g].mean() for g in groups])
        s_full = np.array([s[g].mean() for g in groups])                   # sites fully correlated
        s_ind = np.array([math.sqrt(np.sum(s[g] ** 2)) / g.size for g in groups])   # independent
        c_full, c_ind = float(np.sum((dg / s_full) ** 2)), float(np.sum((dg / s_ind) ** 2))
        report("L17", f"n1 = {n}: rho_n1(i) from the all1 run vs the all2 run, 10 site groups",
               f"chi^2(10) <= {hi:.1f} with sites fully correlated in a group (conservative); "
               "independent-site chi^2 reported",
               f"chi^2 {c_full:.1f} (correlated) / {c_ind:.1f} (independent); max group z "
               f"{np.max(np.abs(dg / s_full)):.2f} / {np.max(np.abs(dg / s_ind)):.2f}",
               c_full <= hi)


# ---- TL1 (R1, L23, L24) ------------------------------------------------------------------------

def hotelling2(X, Y):
    """Two-sample Hotelling T^2 (pooled covariance): F, p, (lo, hi) two-sided 99.73 %, z."""
    nx, ny, p = X.shape[0], Y.shape[0], X.shape[1]
    d = X.mean(0) - Y.mean(0)
    S = ((nx - 1) * np.cov(X, rowvar=False) + (ny - 1) * np.cov(Y, rowvar=False)) / (nx + ny - 2)
    T2 = nx * ny / (nx + ny) * d @ np.linalg.solve(S, d)
    df2 = nx + ny - p - 1
    F = df2 * T2 / (p * (nx + ny - 2))
    z = d / np.sqrt(np.diag(S) * (1 / nx + 1 / ny))
    return F, float(f_dist.sf(F, p, df2)), f_dist.ppf([P_LO, P_HI], p, df2), z


def coarse_bins(d, K=6):
    """The 75 % region of the folded pooled p, cut into K bins of equal folded mass by |m|."""
    pf = 0.5 * (d["p"] + d["p"].T)
    mask, _ = L.hpd_region(pf, 0.75)
    N = d["N"]
    am = np.abs(np.subtract.outer(np.arange(N + 1), np.arange(N + 1)))
    w = np.bincount(am[mask], weights=pf[mask], minlength=N + 1)
    edges = np.searchsorted(np.cumsum(w) / w.sum(), np.arange(1, K) / K)
    lab = np.full(pf.shape, -1)
    lab[mask] = np.searchsorted(edges, am[mask], side="right")
    return lab, K


def block_fractions(o, lab, K, B=20):
    """Per block: fraction of [series] samples in each coarse bin (B x K)."""
    B1, B2 = series_blocks(o, B)
    cells = lab[B1.astype(int), B2.astype(int)]
    return np.stack([(cells == k).mean(1) for k in range(K)], axis=1)


def test_TL1():
    import fig_largeN as FG
    data = tl1()
    for d in data:
        for lev in FG.LEVELS:
            m = d[lev]["mass"]
            report("L19", f"({d['letter']}) HPD {lev:.0%}: enclosed (unsmoothed) mass, selection on p "
                   f"smoothed 1.5 cells", "within 1 % of target", f"{m:.4f}", abs(m - lev) < 0.01)
        ours, pub, ok = FG.topology(d)
        report("L20", f"({d['letter']}) beta = {d['beta']}: components (75 %, 25 %) vs [YY] Fig. 1 "
               "(Part E.1; (c) tips on opposite sides, (d) at n1 > n2)", f"{pub}", f"{ours}"
               + "".join(f"; {int(lev * 100)} %: " + ", ".join(
                   f"[{FG.fmt_box(FG.union_box([c]))}, {c['cells']} cells]" for c in d[lev]["comps"])
                   for lev in FG.LEVELS), ok)
        for lev, lab, ob, pb, df in FG.extents(d):
            report("L21", f"({d['letter']}) {int(lev * 100)} %{(' ' + lab) if lab else ''}: extents vs "
                   "[YY] digitised contours", "each within +- 10 particles",
                   f"ours {FG.fmt_box(ob)} vs [YY] {FG.fmt_box(pb)}; max diff {df}", df <= 10)
        if d["letter"] == "d":
            per = [FG.mean_n(L.p_matrix(o)[0]) for o in d["outs"]]
            diff = np.array([a - b for a, b in per])
            m, e = diff.mean(), diff.std(ddof=1) / math.sqrt(diff.size)
            report("L25", "(d) beta1 = 0.265 < beta2 = 0.285: <n1> - <n2> > 0, not folded",
                   "sign (> 0 in every seed)", f"{m:.2f} +- {e:.2f} (z = {m / e:+.1f}); per seed "
                   + ", ".join(f"{x:.1f}" for x in diff), bool(np.all(diff > 0)))
        else:
            for r in d["runs"]:
                report("L26", f"({d['letter']}) beta = {d['beta'][0]:g}, seed {r['seed']} ({r['init']}): "
                       "ergodicity record", "report (caption)",
                       f"sign changes of n1 - n2: {r['sign_changes']}; sum|p - p_fold| = "
                       f"{r['sum_abs_p_fold']:.4f}; rms z of p - p^T = {r['rms_z_asym']:.3f}", "report")
    # L22: init independence, folded, 75 % region in 6 |m| bins, block fractions from [series]
    for fam in ("R1", "L23"):
        for d in tl1(fam):
            if d["beta"] not in ((0.275, 0.275), (0.265, 0.265)):
                continue
            lab, K = coarse_bins(d)
            X = {}
            for o in d["outs"]:
                ini = o["header"]["init"].split()[0]
                X.setdefault(ini, []).append(block_fractions(o, lab, K))   # |m| bins: folded
            Y = np.vstack(X["empty"])
            for ini in ("all1", "all2"):
                if ini not in X:
                    continue
                Xi = np.vstack(X[ini])
                F, pv, (lo, hi), z = hotelling2(Xi, Y)
                zm = zmax_t(Xi.shape[0] + Y.shape[0] - 2)
                nbad = int(np.sum(np.abs(z) > zm))
                report("L22", f"{fam} beta = {d['beta'][0]:g}: {ini} vs empty runs, folded occupation of "
                       f"the 75 % region in {K} |m| bins, two-sample T^2 over 20-block fractions",
                       f"F({K},{Xi.shape[0] + Y.shape[0] - K - 1}) in two-sided 99.73 %; no abs(z) > {zm:.2f}",
                       f"F = {F:.3f} in [{lo:.3f}, {hi:.3f}]? p = {pv:.3f}; {Xi.shape[0]} vs {Y.shape[0]} "
                       f"blocks; max abs(z) = {np.max(np.abs(z)):.2f}", bool(lo <= F <= hi and nbad == 0))
    # L23: run-length doubling, L23 (5 x 4e7) vs R1 (5 x 2e7)
    d23 = tl1("L23")
    nfail = ntot = 0
    for a, b in zip(data, d23):
        for lev in FG.LEVELS:
            seeds_a = [hpd_single(o, lev) for o in a["outs"]]
            seeds_b = [hpd_single(o, lev) for o in b["outs"]]
            ea, eb_ = FG.union_box(a[lev]["comps"]), FG.union_box(b[lev]["comps"])
            sa = np.std([FG.union_box(c) for c in seeds_a], axis=0, ddof=1) / math.sqrt(len(seeds_a))
            sb = np.std([FG.union_box(c) for c in seeds_b], axis=0, ddof=1) / math.sqrt(len(seeds_b))
            sig = np.hypot(sa, sb)
            dd = np.array(eb_) - np.array(ea)
            okx = np.all((np.abs(dd) < 2 * sig) | (np.abs(dd) <= 1))
            mask = a[lev]["mask"]
            ma = [float(L.p_matrix(o)[0][mask].sum()) for o in a["outs"]]
            mb = [float(L.p_matrix(o)[0][mask].sum()) for o in b["outs"]]
            dm = np.mean(mb) - np.mean(ma)
            sm = math.hypot(np.std(ma, ddof=1) / math.sqrt(len(ma)), np.std(mb, ddof=1) / math.sqrt(len(mb)))
            okm = abs(dm) < 2 * sm
            ntot += 1
            nfail += not (okx and okm)
            report("L23", f"({a['letter']}) {int(lev * 100)} %: T = 4e7 (L23) vs 2e7 (R1) per seed, "
                   "5 seeds each: extents of the union and mass of the R1 region",
                   "changes < 2 sigma (seed scatter; extents: or <= 1 particle)",
                   f"extents R1 {FG.fmt_box(ea)} -> L23 {FG.fmt_box(eb_)}, change {tuple(int(x) for x in dd)} "
                   f"vs 2 sigma ({', '.join(f'{2 * x:.1f}' for x in sig)}); mass of the R1 region "
                   f"{np.mean(ma):.4f} -> {np.mean(mb):.4f} (change {dm:+.4f}, 2 sigma {2 * sm:.4f}); "
                   f"components {len(a[lev]['comps'])} -> {len(b[lev]['comps'])}", bool(okx and okm))
    report("L23", "rows outside 2 sigma", "report (about 5 % of rows by chance at 2 sigma)",
           f"{nfail} of {ntot}", "report")
    # L24: error honesty, 20 seeds at N = 200, beta = 0.275 (R1 panel (b) + 15 L24 runs)
    out = L.execute(L.l24_runs())
    outs = data[1]["outs"] + [out[r.name] for r in L.l24_runs()]
    v, e = [], []
    for o in outs:
        p = L.p_matrix(o)[0]
        am = np.abs(np.subtract.outer(np.arange(p.shape[0]), np.arange(p.shape[0])))
        v.append(float((am * p).sum()))
        B1, B2 = series_blocks(o)
        bm = np.abs(B1 - B2).mean(1)
        e.append(float(bm.std(ddof=1) / math.sqrt(bm.size)))
    v, e = np.array(v), np.array(e)
    w = 1 / e ** 2
    mean = float(np.sum(w * v) / w.sum())
    z = (v - mean) / e
    c = float(np.sum(z ** 2))
    lo, hi = chi2.ppf([P_LO, P_HI], v.size - 1)
    report("L24", f"N = 200, beta = 0.275, {v.size} seeds: <|n1 - n2|> per seed (from p) vs its block "
           "error (20 blocks of the [series])", f"chi^2 over {v.size - 1} dof in [{lo:.1f}, {hi:.1f}]",
           f"chi^2 = {c:.1f}; mean {mean:.3f}, seed scatter {v.std(ddof=1):.3f} vs rms block error "
           f"{math.sqrt(np.mean(e ** 2)):.3f}; max abs(z) = {np.max(np.abs(z)):.2f}", bool(lo <= c <= hi))


def hpd_single(o, lev):
    import fig_largeN as FG
    return FG.hpd(L.p_matrix(o)[0], lev)["comps"]


# =============================================================================

RUNS = {"L1": l1_runs, "L3": l3_runs, "L4": l4_runs, "QI": l4_runs,
        "L33q": lambda: L.r4_runs((4, 6)) + L.r5_pending((4, 6)),
        "L33": lambda: L.r4_runs() + L.r5_pending(), "L12": L.r9_runs, "L29": L.r9_runs,
        "L5": L.r6_runs, "L6": L.r6_runs, "L7": L.r6_runs, "L8": L.r6_runs, "L9": L.r6_runs,
        "L10": L.r6_runs, "Lw": lambda: L.r6_runs(warm=True),
        "TL1": lambda: L.r1_runs() + L.l23_runs() + L.l24_runs(), "TL2": L.r2_runs,
        "RI": lambda: L.r1_runs() + L.r2_runs(),
        "TL4": lambda: L.r4_runs(L.R4_LARGE) + L.r5_pending(L.R5_LARGE)}

QUICK = ["L1", "L2", "L3", "L4", "QI", "L42", "L43", "L44", "L33q"]
TESTS = {"L1": test_L1, "L2": test_L2, "L3": test_L3, "L4": test_L4, "QI": test_quick_identities,
         "L42": test_L42, "L43": test_L43, "L44": test_L44,
         "L33q": lambda: test_L33((4, 6)), "L33": test_L33, "L12": test_L12, "L29": test_L29,
         "L5": test_L5, "L6": test_L6, "L7": test_L7_L8, "L8": test_L7_L8, "L9": test_L9_L18_R6,
         "L10": test_L10, "Lw": test_warm, "L4r6": test_L4_r6,
         "RI": test_R1R2_identities, "TL1": test_TL1, "TL2": test_TL2, "TL4": test_TL4,
         "SC": test_scope, "L45": test_L45}
ALL = ["L1", "L2", "L3", "L4", "QI", "L33", "L12", "L29", "L5", "L6", "Lw", "L7", "L9", "L10",
       "RI", "TL2", "TL1", "TL4", "SC", "L42", "L43", "L44", "L45"]


def main(argv):
    t0 = time.time()
    if "--quick" in argv:
        names = QUICK
    else:
        names = [a for a in argv if a in TESTS] or ALL
    if "--runs-only" in argv:          # PC: make the run files of these tests, no analysis
        if "L1" in names:
            run_b1()
        if "L4" in names:
            fresh_l4()
        runs = {r.name: r for n in names if n in RUNS for r in RUNS[n]()}
        L.execute(list(runs.values()))
        if "L33" in names or "L33q" in names:
            L.write_r5_ensemble(L.R5_NS if "L33" in names else (4, 6))
        if "TL4" in names:
            L.write_r5_ensemble(L.R5_LARGE)
        print(f"{len(runs)} run files present for {', '.join(names)}; {time.time() - t0:.0f} s wall")
        return 0
    if "--l4-ref" in argv:
        global L4_REF
        L4_REF = argv[argv.index("--l4-ref") + 1]
        names = list(names) + ["L4r6"]
    if "--no-run" in argv:             # cloud: analyse the PC files, never start tasep2
        L.NO_RUN = True
    global FRESH
    FRESH = set(names) >= set(ALL)        # every test run: rewrite the report from scratch
    for n in dict.fromkeys(names):
        TESTS[n]()
    write_report()
    nf = sum(1 for r in RESULTS if r[4] == "FAIL")
    print(f"{len(RESULTS)} rows, {nf} FAIL, {time.time() - t0:.0f} s wall")
    return 1 if nf else 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
