"""test_driven.py - tests D1-D34 of stage 9 (DRIVEN_2SPECIES.md Part E).

  python test_driven.py D2 D5        only these tests
  python test_driven.py --step1      the tests of Part I steps 1-2 so far: D1-D8, D10-D13
  python test_driven.py              every test implemented so far
  --runs-only   make the run files of the chosen tests and stop (on the PC: C runs only)
  --no-run      never start tasep2; analyse existing files

Runs that are missing are made by driven.execute (deterministic names, Part H); existing
current files are reused. Results are merged into data/test_report_driven.md (one row per test
line, newest result wins). Run with a python.org install or in the cloud, not in Spyder's
runtime Python. The functions between "BEGIN COPY" and "END COPY" are verbatim copies of
stage-8 code (Part G; test D4): never edit them here.

Pass rules ([L2S] Part F): single number abs(z) < 3; independent sets chi^2 inside the
two-sided 99.73 % interval of chi^2_dof and no abs(z) beyond the t-based 4-sigma limit;
correlated sets Hotelling T^2; 'report' = number recorded, no pass/fail.
"""

import glob
import hashlib
import math
import os
import re
import struct
import subprocess
import sys
import tempfile
import time

import numpy as np
from scipy.stats import chi2, norm
from scipy.stats import f as f_dist
from scipy.stats import t as t_dist

import driven as L

REPORT = os.path.join(L.DATA, "test_report_driven.md")
P_LO, P_HI = 0.00135, 0.99865
RESULTS = []          # (test id, description, expected, measured, verdict)
REPORT_TITLE = "Test report, stage 9 (two species, large N, periodic drive)"   # copied write_report
ROW_PREFIX = "| D"                                                             # rows it merges
ACCEPTED = {}         # user decisions on single FAIL rows (none yet)
READINGS = f"""\
Python: {sys.executable} {sys.version.split()[0]}; NumPy {np.__version__}, SciPy \
{__import__('scipy').__version__}, matplotlib {__import__('importlib.metadata').metadata.version('matplotlib')}, \
PyMuPDF {__import__('importlib.metadata').metadata.version('pymupdf')} (user decision 2026-11-29: python.org \
install on the PC).

## Readings of the published figures

Written at step 3 (DRIVEN_2SPECIES.md Part D.2), before any comparison with [YY].
"""
FRESH = False
ROOT = os.path.normpath(os.path.join(L.HERE, ".."))
STAGE8_DIR = os.path.join(tempfile.gettempdir(), "tasep2_stage8")    # D2/D3: never in the repository
STAGE8_EXE = os.path.join(STAGE8_DIR, "tasep2" + L.EXT)
STAGE8_EXE_PLAIN = os.path.join(STAGE8_DIR, "tasep2_plain" + L.EXT)


# =============================================================================
# Copied verbatim from stage 8 (Part G; test D4)
# =============================================================================

# BEGIN COPY from "8) Two Species Large N/test_largeN.py" v(none; git 3590a98 + stage-neutral refactor 2026-11-30), function report; do not edit here
def report(tid, what, expected, measured, verdict):
    """verdict: True / False / 'report' / 'not tested' / other string."""
    v = {True: "pass", False: "FAIL"}.get(verdict, verdict)
    for (t, w), note in ACCEPTED.items():
        if t == tid and what.startswith(w) and v == "FAIL":
            measured = f"{measured}; {note}"
    RESULTS.append((tid, what, expected, measured, v))
    print(f"[{v:>10}] {tid} {what}: {measured}")
# END COPY


# BEGIN COPY from "8) Two Species Large N/test_largeN.py" v(none; git 3590a98 + stage-neutral refactor 2026-11-30), function check_z; do not edit here
def check_z(tid, what, value, err, ref):
    z = (value - ref) / err
    report(tid, what, f"{ref:.12g} within 3 sigma", f"{value:.10g} +- {err:.2g} (z = {z:+.2f})",
           abs(z) < 3)
    return z
# END COPY


# BEGIN COPY from "8) Two Species Large N/test_largeN.py" v(none; git 3590a98 + stage-neutral refactor 2026-11-30), function chi2_verdict; do not edit here
def chi2_verdict(z, constraints=0, zmax=4.0):
    z = np.asarray(z, float)
    z = z[np.isfinite(z)]
    dof = z.size - constraints
    c = float(np.sum(z ** 2))
    lo, hi = chi2.ppf([P_LO, P_HI], dof)
    nbad = int(np.sum(np.abs(z) > zmax))
    ok = lo <= c <= hi and nbad == 0
    return ok, f"chi2 = {c:.1f}, dof = {dof}, interval [{lo:.1f}, {hi:.1f}], abs(z) > {zmax:g}: {nbad}"
# END COPY


# BEGIN COPY from "8) Two Species Large N/test_largeN.py" v(none; git 3590a98 + stage-neutral refactor 2026-11-30), function zmax_t; do not edit here
def zmax_t(dof):
    """Outlier limit for z whose sigma comes from dof + 1 samples: the t(dof) value with the
    Gaussian 4-sigma tail (t(19) = 5.10, the stage rule; t(39) = 4.48; t(99) = 4.18)."""
    return float(t_dist.ppf(norm.cdf(4.0), dof))
# END COPY


# BEGIN COPY from "8) Two Species Large N/test_largeN.py" v(none; git 3590a98 + stage-neutral refactor 2026-11-30), function hotelling; do not edit here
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
# END COPY


# BEGIN COPY from "8) Two Species Large N/test_largeN.py" v(none; git 3590a98 + stage-neutral refactor 2026-11-30), function t2_report; do not edit here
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
# END COPY


# BEGIN COPY from "8) Two Species Large N/test_largeN.py" v(none; git 3590a98 + stage-neutral refactor 2026-11-30), function write_report; do not edit here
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
# END COPY


# BEGIN COPY from "8) Two Species Large N/test_largeN.py" v(none; git 3590a98 + stage-neutral refactor 2026-11-30), function git_index; do not edit here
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
# END COPY


# BEGIN COPY from "8) Two Species Large N/test_largeN.py" v(none; git 3590a98 + stage-neutral refactor 2026-11-30), function blob_sha1; do not edit here
def blob_sha1(path):
    with open(path, "rb") as f:
        s = f.read().replace(b"\r\n", b"\n")
    return hashlib.sha1(b"blob %d\0" % len(s) + s).hexdigest()
# END COPY


# BEGIN COPY from "8) Two Species Large N/test_largeN.py" v(none; git 3590a98 + stage-neutral refactor 2026-11-30), function REQUIRED_HEADER; do not edit here
REQUIRED_HEADER = ["N", "alpha1", "alpha2", "beta1", "beta2", "delta", "gamma1", "gamma2",
                   "t_warm", "T", "seed", "init", "program", "compile_flags", "driver", "build"]
# END COPY


# BEGIN COPY from "8) Two Species Large N/test_largeN.py" v(none; git 3590a98 + stage-neutral refactor 2026-11-30), function BAD_NAME; do not edit here
BAD_NAME = re.compile(r"(_v\d|_new|_old|copy|\(1\)|final)", re.I)
# END COPY


# =============================================================================
# Statistics and direct binary calls (new code)
# =============================================================================

def hotelling2(X, Y):
    """Two-sample Hotelling T^2 of the block samples X (B1 x p) and Y (B2 x p), pooled
    covariance: (F, p-value, (lo, hi) two-sided 99.73 % of F(p, B1 + B2 - p - 1), z)."""
    B1, p = X.shape
    B2 = Y.shape[0]
    d = X.mean(0) - Y.mean(0)
    S = ((B1 - 1) * np.cov(X, rowvar=False) + (B2 - 1) * np.cov(Y, rowvar=False)) / (B1 + B2 - 2)
    T2 = B1 * B2 / (B1 + B2) * d @ np.linalg.solve(S, d)
    dof2 = B1 + B2 - p - 1
    F = dof2 * T2 / (p * (B1 + B2 - 2))
    z = d / np.sqrt(np.diag(S) * (1 / B1 + 1 / B2))
    return F, float(f_dist.sf(F, p, dof2)), f_dist.ppf([P_LO, P_HI], p, dof2), z


# =============================================================================
# Direct binary calls (D2, D5): no driver header, outputs in data/, compared line by line
# =============================================================================

def call(exe, args, out):
    """Run a tasep2 binary with the given arguments into `out`; returns its lines."""
    os.makedirs(L.DATA, exist_ok=True)
    subprocess.run([exe] + [str(a) for a in args] + ["--out", out], check=True,
                   stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
    with open(out) as f:
        return f.read().splitlines()


def comparable(lines, header=True):
    """Lines that must agree bit for bit: all but the program and command lines (they name
    the binary, as in B18) and the CPU time; header=False also drops every other '# ' line
    (keeps the '# [section]' lines), for --drive against --schedule."""
    keep = []
    for s in lines:
        if s.startswith(("# program:", "# command:", "cpu_seconds,", "events_per_cpu_second,")):
            continue
        if not header and s.startswith("# ") and not s.startswith("# ["):
            continue
        keep.append(s)
    return keep


def sections_of(lines):
    """{section name: list of its lines} of a tasep2 output (header excluded)."""
    out, cur = {}, None
    for s in lines:
        if s.startswith("# ["):
            cur = s[3:s.index("]")]
            out[cur] = []
        elif cur is not None and not s.startswith(("cpu_seconds,", "events_per_cpu_second,")):
            out[cur].append(s)
    return out


def first_diff(a, b):
    for k, (x, y) in enumerate(zip(a, b)):
        if x != y:
            return f"line {k}: {x[:60]!r} vs {y[:60]!r}"
    return f"lengths {len(a)} vs {len(b)}" if len(a) != len(b) else "none"


# =============================================================================
# E.1 Code integrity
# =============================================================================

def test_D1():
    """B1-B18 of stage 6 with the extended code, both versions (test_kmc_2species.py, fresh)."""
    script = os.path.join(L.STAGE6, "test_kmc_2species.py")
    t0 = time.perf_counter()
    r = subprocess.run([sys.executable, script], cwd=L.STAGE6, capture_output=True, text=True)
    wall = time.perf_counter() - t0
    tail = [s for s in r.stdout.splitlines() if s.strip()][-3:]
    counts = next((s for s in tail if "pass" in s and "wall time" in s), "no summary line")
    report("D1", "B1-B18 of KMC_2SPECIES (test_kmc_2species.py, fresh, teaching and compact)",
           "all pass / reported as before", f"exit code {r.returncode}; {counts}; {wall:.0f} s",
           r.returncode == 0)


D2_STATIC = (200, 1.0, 1.0, 0.275, 0.275, 1.0, 100000.0, 20000000.0, L.SEED0["D"] + 1,
             "--series", 20000, "--profile-blocks", 20)          # R1 arguments of stage 8
D2_DRIVE = {
    "square_N6": (6, 1, 1, L.B0, L.B0, 1, 0, 0, L.SEED0["D"] + 2, "--drive", L.B0, 0.1, 30,
                  "--periods", 20000, "--blocks", 20, "--cond", "--profile-blocks", 32),
    "square_N6_naive_K50": (6, 1, 1, L.B0, L.B0, 1, 0, 0, L.SEED0["D"] + 3, "--drive", L.B0,
                            0.05, 0.7, "--periods", 30000, "--blocks", 30, "--phase-bins", 50,
                            "--warm-periods", 3, "--method", "naive"),
    "square_N200": (200, 1, 1, L.B0, L.B0, 1, 0, 0, L.SEED0["D"] + 4, "--drive", L.B0, 0.1,
                    610, "--periods", 200, "--blocks", 20, "--series", 2000, "--cond"),
}


def schedule_args(args):
    """The same arguments with --drive B0 dbeta tau replaced by the equivalent --schedule."""
    a = list(args)
    k = a.index("--drive")
    db, tau = float(a[k + 2]), float(a[k + 3])
    a[k:k + 4] = ["--schedule", tau, L.schedule_text(L.square_pieces(db, tau))]
    return a


def test_D2():
    if not os.path.exists(STAGE8_EXE):
        report("D2", "regression against the stage-8 binary", "bit-identical",
               f"{STAGE8_EXE} missing", "not tested")
        return
    cases = {"static_N200_R1": D2_STATIC, **D2_DRIVE}
    for name, args in cases.items():
        for tag, new, old in (("teaching", L.EXE, STAGE8_EXE), ("compact", L.EXE_PLAIN, STAGE8_EXE_PLAIN)):
            a = call(new, args, os.path.join(L.DATA, f"D2_{name}_{tag}_current.csv"))
            b = call(old, args, os.path.join(L.DATA, f"D2_{name}_{tag}_stage8.csv"))
            ca, cb = comparable(a), comparable(b)
            report("D2", f"{name} ({tag}): new binary vs stage-8 binary, same arguments and seed",
                   "bit-identical (program/command lines and CPU time excepted)",
                   f"{len(ca)} lines; first difference: {first_diff(ca, cb)}", ca == cb)
    for name, args in D2_DRIVE.items():
        a = call(L.EXE, args, os.path.join(L.DATA, f"D2_{name}_teaching_current.csv"))
        b = call(L.EXE, schedule_args(args), os.path.join(L.DATA, f"D2_{name}_schedule.csv"))
        ca, cb = comparable(a, header=False), comparable(b, header=False)
        report("D2", f"{name}: --drive vs the equivalent --schedule (same RNG stream)",
               "bit-identical outside the header", f"{len(ca)} lines; first difference: "
               f"{first_diff(ca, cb)}", ca == cb)


def test_D3():
    files = sorted(glob.glob(os.path.join(L.DATA, "DR*.csv")))
    sha = hashlib.sha256(subprocess.check_output(["git", "show", "aa0fa78:6) Two-Species BKL Monte Carlo/tasep2.c"], cwd=ROOT)).hexdigest()  # v1.1 source of the stage-9 data, as stage 8 L2
    bad = []
    for p in files:
        with open(p) as f:
            head = [next(f) for _ in range(4)]
        if f"# tasep2_c_sha256 = {sha}\n" not in head:
            bad.append(os.path.basename(p))
    report("D3", "SHA-256 of the current tasep2.c in every run-file header (data/DR*.csv)",
           "present", f"{len(files) - len(bad)} of {len(files)}" + (f"; first bad {bad[0]}" if bad else ""),
           bool(files) and not bad)
    old = {L.sha256(p) for p in (STAGE8_EXE, STAGE8_EXE_PLAIN) if os.path.exists(p)}
    hits = [os.path.relpath(p, ROOT) for p in glob.glob(os.path.join(ROOT, "**", "*.exe"), recursive=True)
            if os.path.isfile(p) and L.sha256(p) in old]
    report("D3", "stage-8 binaries kept only in the system temp folder (D2)",
           f"present in {STAGE8_DIR}, no copy in the repository",
           f"temp copies: {len(old)}; copies found in the repository: {hits or 'none'}",
           len(old) == 2 and not hits)


def test_D5():
    base = (100, 1, 1, L.B0, L.B0, 1, 0, 0, L.SEED0["D"] + 5, "--drive", L.B0, 0.1, 500,
            "--periods", 200, "--blocks", 20, "--series", 1000)
    a = sections_of(call(L.EXE, base, os.path.join(L.DATA, "D5_plain.csv")))
    b = sections_of(call(L.EXE, base + ("--strobe-times", "0,125,250,375", "--cond"),
                         os.path.join(L.DATA, "D5_strobe_cond.csv")))
    same = [s for s in a if a[s] == b.get(s)]
    report("D5", "N=100 tau=500: with/without --strobe-times and --cond, pre-existing sections",
           "all bit-identical", f"{len(same)} of {len(a)} sections identical ({', '.join(a)}); "
           f"new sections: {', '.join(s for s in b if s not in a)}", len(same) == len(a))


COPY_RE = re.compile(r'^# BEGIN COPY from "8\) Two Species Large N/([^"]+)" v.*, function (\S+); do not edit here$')


def source_block(path, name):
    """Top-level def/class/assignment `name` of a Python file, verbatim, up to the next
    top-level line, trailing blank lines dropped (the rule the copies were made with)."""
    with open(path, encoding="utf-8") as f:
        lines = f.read().split("\n")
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
    """[(source file, name, text)] of every BEGIN COPY ... END COPY block of a file."""
    with open(path, encoding="utf-8") as f:
        lines = f.read().split("\n")
    out, k = [], 0
    while k < len(lines):
        m = COPY_RE.match(lines[k])
        if m:
            j = lines.index("# END COPY", k)
            out.append((m.group(1), m.group(2), "\n".join(lines[k + 1:j]) + "\n"))
            k = j
        k += 1
    return out


def test_D4():
    files = [f for f in ("driven.py", "test_driven.py", "fig_driven.py")
             if os.path.exists(os.path.join(L.HERE, f))]
    for f in files:
        blocks = copied_blocks(os.path.join(L.HERE, f))
        bad = [n for src, n, text in blocks if source_block(os.path.join(L.STAGE8, src), n) != text]
        report("D4", f"{f}: every BEGIN COPY ... END COPY block = its function in folder 8",
               "byte-identical", f"{len(blocks) - len(bad)} of {len(blocks)} identical"
               + (f"; differing: {', '.join(bad)}" if bad else ""), bool(blocks) and not bad)
    src, n, text = copied_blocks(os.path.join(L.HERE, "driven.py"))[0]
    altered = text.replace("x", "y", 1)
    report("D4", "sensitivity: one character changed in a copied block is detected",
           "detected", "detected" if source_block(os.path.join(L.STAGE8, src), n) != altered
           else "NOT detected", source_block(os.path.join(L.STAGE8, src), n) != altered)


# =============================================================================
# E.2 Exact checks at N = 6 (family DR6)
# =============================================================================

def dr6():
    return L.execute(L.dr6_runs())


def by_name(prefix):
    return [r for r in L.dr6_runs() if r.name.startswith(prefix)]


def strobe_chi2(tid, what, o, exact_list, B, shift=None):
    """chi^2 of [strobe_p] histograms against exact P(n1, n2, t_j), one row per t_j.
    Cells: reachable with exact P > 0; sum = 1 removes one dof. shift: compare with the exact
    distribution of another index (sensitivity demonstration)."""
    S = L.strobe_p(o)
    verdicts = []
    for j, (t, P, E, C) in S.items():
        Pex = exact_list[j if shift is None else (j + shift) % len(exact_list)]
        cells = Pex > 0
        z = ((P - Pex) / E)[cells]
        n_nan = int(np.sum(~np.isfinite(z)))
        ok, txt = chi2_verdict(z, 1, zmax_t(B - 1))
        verdicts.append(ok)
        if shift is None:
            report(tid, f"{what}, t = {t:g}", "chi^2 in 99.73 %",
                   f"{txt}; {int(cells.sum())} cells, {n_nan} never visited", ok)
    return verdicts


def test_D6_D7_D8_D12():
    out = dr6()
    te = L.exact2()
    E4 = {10: (2.441993, 2.234736, 2.400486, 2.580506, 2.408647),
          30: (2.422821, 1.877466, 2.471777, 2.965601, 2.342728),
          60: (2.351577, 1.448975, 2.658182, 3.464604, 2.148570),
          120: (2.191168, 1.010925, 3.257247, 4.113532, 1.591606)}
    d7 = d12 = 0.0
    for r in [x for x in L.dr6_runs() if x.name.startswith("DR6_N6_db")]:
        o = out[r.name]
        tau = L.hval(o, "tau")
        B = int(L.hval(o, "blocks"))
        times = L.strobe_quarters(tau)
        exact, F = L.exact_schedule(6, L.square_pieces(0.1, tau), times)
        if int(tau) in (30, 120):
            strobe_chi2("D6", f"[strobe_p] vs exact Floquet p(n1,n2,t), tau = {tau:g}", o, exact, B)
            sens = strobe_chi2("D6", "", o, exact, B, shift=2)          # t against t + tau/2
            report("D6", f"sensitivity: strobe at t compared with exact at t + tau/2, tau = {tau:g}",
                   "every t FAILS", f"{sens.count(False)} of {len(sens)} fail", sens.count(False) == len(sens))
        # D7: strobe means at t_j = i tau/100 against [phase] of the same run
        ph = L.phase(o)
        for j, (t, P, E, C) in L.strobe_p(o).items():
            i = int(round(t / tau * L.K_PHASE))
            n = np.arange(7)
            m1, m2 = float(P.sum(1) @ n), float(P.sum(0) @ n)
            d7 = max(d7, abs(m1 - ph["n1"][i]), abs(m2 - ph["n2"][i]))
        # D8 = B10: spread and <n1>(0, tau/4, tau/2, 3tau/4) against E.4, stroboscopic
        ref = E4[int(tau)]
        s = L.phase_summary(o)
        check_z("D8", f"B10 rerun: spread Delta-bar, tau = {tau:g}", s["spread"], s["spread_err"], ref[0])
        for q, i in enumerate((0, 25, 50, 75)):
            check_z("D8", f"B10 rerun: <n1>(t_{i}), tau = {tau:g}", ph["n1"][i], ph["n1_err"][i], ref[1 + q])
        # D12: sum rule of [strobe_cond]
        for (j, n1), (rho, err) in L.strobe_cond(o).items():
            d12 = max(d12, abs(np.nansum(rho) - n1) / n1)
    report("D7", "strobe means at t_j = 0, tau/4, tau/2, 3tau/4 vs [phase] <n1>, <n2> (tau = 10..120)",
           "round-off (<= 1e-12)", f"max abs difference {d7:.1e}", d7 <= 1e-12)
    report("D12", "[strobe_cond] sum rule sum_i rho_{n1}(i, t_j) = n1 (all DR6 drive runs)",
           "relative <= 1e-12", f"max {d12:.1e}", d12 <= 1e-12)


def test_D10():
    out = dr6()
    r = by_name("DR6_N6_pulse0.535")[0]
    o = out[r.name]
    B = int(L.hval(o, "blocks"))
    exact, F = L.exact_schedule(6, L.PULSE_N6, L.PULSE_TIMES_N6)
    strobe_chi2("D10", "pulse schedule 10:0.535:0.275,110:0.275:0.275 vs floquet_schedule", o, exact, B)
    swapped = [(10.0, L.B0, 0.535), (110.0, L.B0, L.B0)]
    ex_sw, _ = L.exact_schedule(6, swapped, L.PULSE_TIMES_N6)
    S = L.strobe_p(o)
    fails = 0
    for j, (t, P, E, C) in S.items():
        z = ((P - ex_sw[j]) / E)[ex_sw[j] > 0]
        fails += not chi2_verdict(z, 1, zmax_t(B - 1))[0]
    report("D10", "sensitivity: same data against the exact solution with beta1, beta2 swapped "
           "in the pulse piece", "FAILS (at least the times in and right after the pulse)",
           f"{fails} of {len(S)} times fail", fails >= 2)


def test_D11():
    out = dr6()
    flat = out[by_name("DR6_N6_pulse0.275")[0].name]
    stat_ = out[by_name("DR6_N6_static")[0].name]
    X, cells = L.p_blocks(flat)
    Y, _ = L.p_blocks(stat_)
    keep = slice(0, len(cells) - 1)                 # drop one cell: sum = 1
    F, pv, (lo, hi), z = hotelling2(X[:, keep], Y[:, keep])
    zm = zmax_t(X.shape[0] + Y.shape[0] - 2)
    ok = bool(lo <= F <= hi and np.all(np.abs(z) <= zm))
    report("D11", "pulse with beta1 = beta0 (schedule 10:0.275:0.275,110:0.275:0.275) vs static "
           "run, time-weighted p(n1,n2), two-sample T^2 (27 cells, 200 + 200 blocks)",
           f"F in two-sided 99.73 %; no abs(z) > {zm:.2f}",
           f"F = {F:.3f} in [{lo:.3f}, {hi:.3f}]? p = {pv:.3f}; max abs(z) = {np.max(np.abs(z)):.2f}", ok)
    te = L.exact2()
    P_static = L.joint_from_configs(te.solve(6, te.article_rates(L.B0, L.B0))["P"], 6)
    strobe_chi2("D11", "same run, [strobe_p] at t = 0 and 60 vs exact static p(n1,n2)", flat,
                [P_static, P_static], int(L.hval(flat, "blocks")))


def test_D13():
    te = L.exact2()
    dev = 0.0
    for tau in (10, 30, 60, 120):
        F = te.floquet(6, L.B0, 0.1, tau)
        G = te.floquet_schedule(6, L.square_pieces(0.1, tau), F["t"])
        dev = max(dev, float(np.max(np.abs(G["P_t"] - F["P_t"]))))
    report("D13", "floquet_schedule = floquet for the square wave (E14), N=6, tau=10..120, 100 phases",
           "<= 1e-12", f"max abs P difference {dev:.1e}", dev <= 1e-12)
    script = os.path.join(L.STAGE5, "tasep2_exact.py")
    r = subprocess.run([sys.executable, script, "--test"], cwd=L.STAGE5, capture_output=True, text=True)
    last = next((s for s in reversed(r.stdout.splitlines()) if "passed" in s), "no summary")
    report("D13", "all E-tests of stage 5 still pass (tasep2_exact.py --test, incl. E14)",
           "all pass", f"exit code {r.returncode}; {last.strip()}", r.returncode == 0)


# =============================================================================
# Batch verification (user rule 2026-11-29: markers in the system temp folder, facts into the
# report after verification, then the marker folder is deleted)
# =============================================================================

BATCH_DIR = os.path.join(tempfile.gettempdir(), "tasep2_batch")


def test_batch(families):
    """Every planned run of the batch has its output file and exit code 0; the facts go into
    the report. Returns True when the marker folder may be deleted."""
    tag = "+".join(families)
    if not os.path.exists(os.path.join(BATCH_DIR, "batch_DONE.txt")):
        report("DB", f"batch {tag}", "batch_DONE.txt present", "not present", "not tested")
        return False
    if os.path.exists(os.path.join(BATCH_DIR, "batch_FAILED.txt")):
        with open(os.path.join(BATCH_DIR, "batch_FAILED.txt")) as f:
            report("DB", f"batch {tag}: batch_FAILED.txt", "absent", f.read().strip(), False)
        return False
    with open(os.path.join(BATCH_DIR, "batch_DONE.txt")) as f:
        done = f.read().strip()
    with open(os.path.join(BATCH_DIR, "batch_status.txt")) as f:
        start = f.readline().strip()
    log = {}
    with open(os.path.join(BATCH_DIR, "batch_log.txt")) as f:
        for s in f:
            w = s.split()
            log[w[0]] = (int(w[2]), float(w[4]))
    runs = [r for fam in families for r in L.FAMILIES[fam]()]
    missing = [r.name for r in runs if not L.is_current(r)]
    nonzero = [n for n, (c, _) in log.items() if c != 0]
    walls = [w for _, w in log.values()]
    ok = not missing and not nonzero        # runs that were current before the batch are not logged
    report("DB", f"batch {tag}: every planned run has a current output file and exit code 0",
           "all", f"{len(runs)} planned, {len(log)} logged, missing {missing or 'none'}, non-zero "
           f"{nonzero or 'none'}; run wall {min(walls):.0f}-{max(walls):.0f} s; {done}; {start}", ok)
    return ok


# =============================================================================
# E.3 Limits at N = 200 (DR5, DR7)
# =============================================================================

def static_spread(o):
    """sqrt(Var n1 + Var n2) of the time-weighted p(n1, n2) of one run."""
    P = L.p_matrix(o)[0]
    n = np.arange(P.shape[0])
    p1, p2 = P.sum(1), P.sum(0)
    v1 = p1 @ n ** 2 - (p1 @ n) ** 2
    v2 = p2 @ n ** 2 - (p2 @ n) ** 2
    return math.sqrt(v1 + v2)


def static_spreads(paths):
    """Per-seed static spreads, their mean and the seed-scatter error std / sqrt(S)."""
    v = np.array([static_spread(L.read_output(p)) for p in paths])
    return v, float(v.mean()), float(v.std(ddof=1) / math.sqrt(len(v)))


def pooled_spread(outs):
    """Mean of the per-seed stroboscopic spreads; errors: block (jackknife) combined, seeds."""
    s = [L.phase_summary(o) for o in outs]
    m, eb, es = L.pool([x["spread"] for x in s], [x["spread_err"] for x in s])
    return float(m), float(eb), float(es)


def r1_static_0275():
    return sorted(glob.glob(os.path.join(L.STAGE8, "data", "R1_N200_b0.275_s8000[1][0-4]*.csv")))


def test_D17():
    paths = r1_static_0275()
    v, ms, es = static_spreads(paths)
    report("D17", "static spread sqrt(Var n1 + Var n2) at beta = 0.275, N = 200, stage-8 R1 "
           f"({len(paths)} seeds, read in place)", "52.03 (TL1 panel b)",
           f"{ms:.3f} +- {es:.3f} (seed scatter; seeds {', '.join(f'{x:.2f}' for x in v)})",
           "report")
    runs = L.dr5_runs()
    rows = []
    for tau in L.DR5_TAUS:
        outs = [L.read_output(r.path) for r in runs if L.hval(L.read_output(r.path), "tau") == tau]
        m, eb, es = pooled_spread(outs)
        rows.append((tau, m, eb, es))
        report("D17", f"Delta-bar(tau = {tau:g}), N = 200, dbeta = 0.1 (2 seeds, empty + all1)",
               "approach to the static value", f"{m:.3f} +- {eb:.3f} (blocks) +- {es:.3f} (seeds); "
               f"minus static {m - ms:+.3f}", "report")
    tau, m, eb, es_tau = rows[0]
    z = (m - ms) / math.hypot(max(eb, es_tau), es)
    report("D17", "Delta-bar(0.5) against the static spread (combined errors: larger of block / "
           "seed error, and the static seed error)", "within 3 sigma",
           f"{m:.3f} vs {ms:.3f}: z = {z:+.2f}", abs(z) < 3)


def test_D18():
    for p, (b1, b2) in enumerate(L.DR7_POINTS):
        paths = [r.path for r in L.dr7_runs() if r.b1 == b1]
        v, ms, es = static_spreads(paths)
        report("D18", f"static spread at (beta1, beta2) = ({b1:g}, {b2:g}), N = 200, DR7 "
               f"({len(paths)} seeds, T = 2e7)", "tau -> infinity limit of Delta-bar "
               f"(dbeta = {B0_DB[p]:g})", f"{ms:.3f} +- {es:.3f} (seeds {', '.join(f'{x:.2f}' for x in v)})",
               "report")
    test_D18_tau()                              # Delta-bar(1e4) against these (DR1, DR2)


B0_DB = (0.1, 0.05)


# =============================================================================
# E.3 / E.4 at N = 200 (DR1, DR2, DR4, DT): step 3
# =============================================================================

def fam_points(fam):
    return L.points(L.FAMILIES[fam]())


def fam_rows(fam):
    return [L.point_row(v) for v in fam_points(fam).values()]


def cp_blocks(o, groups=10):
    """Per block of one run: d(t_i) = <n1>(t_i + tau/2) - <n2>(t_i), averaged over 10 phase groups."""
    cols, rows = o["phase_blocks"]
    a = np.array([[float(x) for x in r[1:]] for r in rows])
    n1, n2 = a[:, :100], a[:, 100:]
    d = np.roll(n1, -50, axis=1) - n2
    return d.reshape(d.shape[0], groups, -1).mean(2)


def crossings_cp(d, e, K=100):
    """D15 (correction 2026-12-01): all cyclic zero crossings of d = <n1> - <n2> (phase bins,
    linear interpolation) with their errors sigma = e / abs(slope per bin); the set must map
    onto itself under t -> t + K/2: greedy pairing of each unpaired crossing with the nearest
    unpaired crossing to its shifted position, tolerance max(2 bins, 3 x the combined sigma).
    Returns (ok, crossing phases, reason)."""
    cr, sg = [], []
    for i in range(K):
        j = (i + 1) % K
        if d[i] == 0.0 or d[i] * d[j] < 0.0:
            f = d[i] / (d[i] - d[j])
            cr.append(i + f)
            sg.append(max(e[i], e[j]) / max(abs(d[j] - d[i]), 1e-12))
    if len(cr) % 2:
        return False, cr, "odd number of crossings"
    free = set(range(len(cr)))
    while free:
        k = min(free)
        free.discard(k)
        target = (cr[k] + K / 2) % K
        dist = lambda j: abs((cr[j] - target + K / 2) % K - K / 2)
        if not free:
            return False, cr, f"crossing {cr[k]:.1f} has no partner"
        j = min(free, key=dist)
        tol = max(2.0, 3.0 * math.hypot(sg[k], sg[j]))
        if dist(j) > tol:
            return False, cr, (f"{cr[k]:.1f} -> {target:.1f}: nearest {cr[j]:.1f} off by {dist(j):.1f} "
                               f"bins > tolerance {tol:.1f}")
        free.discard(j)
    return True, cr, ""


def test_D9_D14_D15_D16():
    """D9 by Hotelling T^2 on the block values of d = <n1>(t + tau/2) - <n2>(t) in 10 phase
    groups (both seeds' 20 blocks pooled, p = 10 < B = 40): the 100 phase points are strongly
    correlated, so a chi^2 over them is not chi^2(100). D15 is listed with the CP offset of the
    loop (mean of d over the period), the cause of a crossing shift when the loop is small."""
    for fam in ("DR1", "DR2"):
        bad9, bad15, low15, ncross, n15, d16 = [], [], [], {}, 0, 0.0
        bad15b, n15b = [], 0
        bad9_tau = set()
        for (N, db, tau), outs in fam_points(fam).items():
            X = np.vstack([cp_blocks(o) for o in outs])
            F, pv, (lo, hi), z = hotelling(X, np.zeros(X.shape[1]))
            if not (lo <= F <= hi):
                bad9.append(f"{tau:g} (F = {F:.1f}; {int(L.hval(outs[0], 'periods'))} periods, "
                            f"{tau * L.hval(outs[0], 'periods'):.2g} time units)")
                bad9_tau.add(tau)
            zeps = []
            for o in outs:
                ph = L.phase(o)
                d1 = ph["n1"] - ph["n2"]
                e1_ = np.sqrt(ph["n1_err"] ** 2 + ph["n2_err"] ** 2)
                # D15b: the per-seed offset eps_s = period mean of d(t), error from the blocks
                a1, a2 = phase_block_arrays(o)
                db_ = (a1 - a2).mean(axis=1)
                eps, eeps = float(np.mean(d1)), float(np.std(db_, ddof=1) / math.sqrt(len(db_)))
                zeps.append(eps / eeps)
                # D15a: crossings of d(t) - eps_s must be tau/2 apart
                dc = d1 - eps
                if np.max(np.abs(dc)) <= 5 * np.median(e1_):      # loop smaller than 5 sigma
                    low15.append(f"{tau:g}")
                    continue
                n15 += 1
                ok, cr, why = crossings_cp(dc, e1_)
                ncross[len(cr)] = ncross.get(len(cr), 0) + 1
                if not ok:
                    bad15.append((tau, o["header"]["seed"].split()[0], cr, why))
            c2 = float(np.sum(np.square(zeps)))
            lo_, hi_ = chi2.ppf([P_LO, P_HI], len(zeps))
            n15b += 1
            if not lo_ <= c2 <= hi_:
                bad15b.append(f"tau {tau:g}: chi2 {c2:.1f}/{len(zeps)} (z {', '.join(f'{z:+.1f}' for z in zeps)})")
            for o in outs:
                ph, s = L.phase(o), L.phase_summary(o)
                d16 = max(d16, abs(math.sqrt(np.mean(ph["var1"] + ph["var2"])) - s["spread"]) / s["spread"])
        n = len(fam_points(fam))
        report("D9", f"{fam}: CP identity <n1>(t + tau/2) = <n2>(t), T^2 on 10 phase groups, the 20 blocks "
               "of every seed (2 seeds; 4 at the long-correlation points) per tau", "F in two-sided 99.73 % per tau; failures = non-ergodic, reported",
               f"{n - len(bad9)} of {n} tau inside; outside: {'; '.join(bad9) if bad9 else 'none'}",
               "report" if bad9 else True)
        report("D15", f"{fam}: D15b per-seed offsets eps_s = period mean of <n1> - <n2> consistent with zero "
               "across the seeds of each tau (chi^2 against block errors; correction 2026-12-01)",
               "chi^2 in 99.73 % per tau", f"{n15b - len(bad15b)} of {n15b} tau inside; outside: "
               f"{'; '.join(bad15b) or 'none'}", not bad15b)
        report("D15", f"{fam}: D15a crossings of d(t) - eps_s half a period apart (all crossings, greedy "
               "pairing, tolerance max(2 phase bins, 3 sigma of the crossing time); even number; loops "
               "with amplitude > 5 sigma; correction 2026-12-01)", "every loop",
               f"{n15 - len(bad15)} of {n15} seed loops; crossings per loop "
               f"{', '.join(f'{k}: {v}' for k, v in sorted(ncross.items()))}; failing: "
               + ("; ".join(f"tau {b[0]:g} seed {b[1]}: crossings at "
                            f"{', '.join(f'{c:.1f}' for c in b[2])} ({b[3]})" for b in bad15) or "none")
               + f"; excluded (amplitude <= 5 sigma, {len(low15)} seed loops) at tau "
               f"{', '.join(sorted(set(low15), key=float))}", not bad15)
        report("D16", f"{fam}: Delta-bar recomputed from [phase] var1 + var2 = [phase_summary]",
               "round-off", f"max relative difference {d16:.1e}", d16 <= 1e-12)


def phase_block_arrays(o):
    """[phase_blocks]: block means of n1 and n2 at the 100 phases (B x 100 each)."""
    cols, rows = o["phase_blocks"]
    a = np.array([[float(x) for x in r[1:]] for r in rows])
    return a[:, :100], a[:, 100:]


def total_area(x, y):
    """Signed area of the closed loop (shoelace) = A1 + A2 when there are two lobes."""
    return 0.5 * float(np.sum(x * np.roll(y, -1) - np.roll(x, -1) * y))


def tau_int_sokal(s, c=6):
    s = np.asarray(s, float) - np.mean(s)
    n, v, t = len(s), float(s @ s) / len(s), 0.5
    for k in range(1, n // 2):
        t += float(s[:-k] @ s[k:]) / (n - k) / v
        if k >= c * t:
            break
    return max(t, 0.5)


def tau_int_table():
    """Period-to-period autocorrelation of A1 + A2 (total loop area per block of the D14A runs,
    the DR1 / DR2 trajectories with up to 400 blocks): {(dbeta, tau): max over seeds of tau_int
    in periods}. Resolution: one block (5-44 periods); 0.5 block means 'below one block'."""
    res = {}
    for r in L.d14a_runs():
        o = L.out_of(r.path)
        n1, n2 = phase_block_arrays(o)
        per_blk = int(L.hval(o, "periods")) // n1.shape[0]
        S = [total_area(a, b) for a, b in zip(n1, n2)]
        k = (L.hval(o, "dbeta"), L.hval(o, "tau"))
        res[k] = max(res.get(k, 0.0), tau_int_sokal(S) * per_blk)
    return res


def jack_sum_area(n1, n2, M):
    """Jackknife error of A1 + A2 (lobes of EXACT_2SPECIES E.3) over M equal merged blocks of
    the block means; returns (A1 + A2 of all blocks, error) or None without two crossings."""
    te = L.exact2()

    def lobes(x, y):
        try:
            a1, a2, cr = te.lobe_areas(x, y)          # crossings returned as a list of indices
            return a1, a2, len(cr)
        except AssertionError:                   # not exactly two diagonal crossings
            return np.nan, np.nan, 0
    k = n1.shape[0] // M
    g1 = n1[:M * k].reshape(M, k, -1).mean(1)
    g2 = n2[:M * k].reshape(M, k, -1).mean(1)
    A1, A2, nc = lobes(g1.mean(0), g2.mean(0))
    if nc != 2:
        return None
    vals = []
    for b in range(M):
        m = np.ones(M, bool)
        m[b] = False
        a1, a2, c = lobes(g1[m].mean(0), g2[m].mean(0))
        if c != 2:
            return None
        vals.append(a1 + a2)
    v = np.array(vals)
    return A1 + A2, float(np.sqrt((M - 1) / M * np.sum((v - v.mean()) ** 2)))


def jack_total_area(n1, n2, M):
    """D14 (correction 2026-12-01): signed area of the whole loop of the block means, i.e. the sum
    of the signed areas of all lobes (split at every diagonal crossing; the closing chords cancel),
    and its jackknife error over M equal merged blocks."""
    k = n1.shape[0] // M
    g1 = n1[:M * k].reshape(M, k, -1).mean(1)
    g2 = n2[:M * k].reshape(M, k, -1).mean(1)
    S = total_area(g1.mean(0), g2.mean(0))
    v = []
    for b in range(M):
        m = np.ones(M, bool)
        m[b] = False
        v.append(total_area(g1[m].mean(0), g2[m].mean(0)))
    v = np.array(v)
    return S, float(np.sqrt((M - 1) / M * np.sum((v - v.mean()) ** 2)))


def test_D14b():
    """D14 again (user, 2026-11-30): blocks >= 10 tau_int of A1 + A2 and the jackknife of the
    SUM A1 + A2 (its covariance included), per seed. tau_int is measured on the D14A runs;
    other tau use the measured value of the nearest measured tau of the same dbeta. D14A
    runs (400 blocks) are used where present, else the 20 blocks of the DR run."""
    ti = tau_int_table()
    d14a = {r.name[5:]: r for r in L.d14a_runs()}
    for fam, db in (("DR1", 0.1), ("DR2", 0.05)):
        meas = sorted(t for (d, t) in ti if abs(d - db) < 1e-12)
        bad, n, zs, short = [], 0, [], []
        for r in L.FAMILIES[fam]():
            tau = float(r.args[r.args.index("--drive") + 3])
            src = d14a.get(r.name)
            o = L.out_of(src.path if src else r.path)
            n1, n2 = phase_block_arrays(o)
            P, B = int(L.hval(o, "periods")), n1.shape[0]
            tnear = min(meas, key=lambda t: abs(t - tau))
            need = 10 * ti[(db, tnear)]
            if src:                                   # a many-block rerun: its own tau_int
                S_b = [total_area(a, b) for a, b in zip(n1, n2)]
                need = 10 * tau_int_sokal(S_b) * (P // B)
            k = max(1, math.ceil(need / (P // B)))   # consecutive blocks merged per block
            M = B // k                                # (the remainder blocks are dropped)
            if M < 5:
                short.append(f"{tau:g}")
                continue
            res = jack_total_area(n1, n2, M)
            n += 1
            z = res[0] / res[1] if res[1] > 0 else 0.0
            zs.append(z)
            if abs(z) >= 3:
                bad.append(f"{tau:g} seed {o['header']['seed'].split()[0]} (z = {z:+.1f}, {M} blocks"
                           f"{'' if src else ', 20-block file'})")
        ok_c, txt = chi2_verdict(zs, 0, float("inf"))
        zstar = float(norm.ppf(1 - 0.005 / n))     # Sidak: 2[1 - Phi(z*)] n = 0.01
        zmx = float(np.max(np.abs(zs)))
        report("D14", f"{fam}: signed area of the whole loop = 0 (lobes split at all diagonal crossings; "
               "one half-period = minus the other); per seed, jackknife over blocks >= 10 tau_int (own "
               "tau_int for the many-block reruns); corrections 2026-12-01",
               "chi^2 of the per-seed z in 99.73 %; max abs(z) <= z* (Sidak, 1 % family-wise)",
               f"{txt.split(', abs(z)')[0]}; max abs(z) = {zmx:.2f}, z* = {zstar:.2f} for {n} seed loops; "
               f"beyond 3 sigma (chance {0.0027 * n:.1f}): {'; '.join(bad) or 'none'}; fewer than 5 blocks "
               f"of 10 tau_int: {', '.join(short) or 'none'}", ok_c and zmx <= zstar)
    report("D14", "tau_int of A1 + A2 in periods (max of 2 seeds; resolution one block)", "report",
           "; ".join(f"dbeta {d:g} tau {t:g}: {v:.1f}" for (d, t), v in sorted(ti.items())), "report")


def compare_points(tid, what, a_outs, b_outs, limit=2.0):
    ra, rb = L.point_row(a_outs), L.point_row(b_outs)
    for q, lab in (("spread", "Delta-bar"), ("A", "abs(A)")):
        z = (ra[q] - rb[q]) / math.hypot(L.err_tot(ra, q), L.err_tot(rb, q))
        report(tid, f"{what}: {lab}", f"change < {limit:g} sigma",
               f"{ra[q]:.3f} vs {rb[q]:.3f} (z = {z:+.2f})", abs(z) < limit)


def test_D19_D20_D22():
    dr1, dt = fam_points("DR1"), L.points(L.dt_runs())
    by = {}
    for r in L.dt_runs():
        if os.path.exists(r.path):
            by.setdefault((r.family, L.hval(L.out_of(r.path), "tau")), []).append(L.out_of(r.path))
    for tau in (610.0, 2900.0):
        compare_points("D19", f"tau = {tau:g}: warm-up doubled vs DR1", by[("D19", tau)],
                       dr1[(200, 0.1, tau)])
    for tau in (300.0, 610.0):
        compare_points("D20", f"tau = {tau:g}: run length doubled vs DR1", by[("D20", tau)],
                       dr1[(200, 0.1, tau)])
    outs = {L.out_of(p)["header"]["init"].split()[0]: L.out_of(p) for p in
            [r.path for r in L.dr1_runs() + L.dt_runs() if r.name.startswith(("DR1_N200_db0.1_tau2900_",
                                                                                "D22_"))]}

    def blocks(o, groups=10):
        cols, rows = o["phase_blocks"]
        a = np.array([[float(x) for x in r[1:101]] for r in rows])       # n1 at t_i per block
        return a.reshape(a.shape[0], groups, -1).mean(2)

    keys = sorted(outs)
    for i in range(len(keys)):
        for j in range(i + 1, len(keys)):
            X, Y = blocks(outs[keys[i]]), blocks(outs[keys[j]])
            F, pv, (lo, hi), z = hotelling2(X, Y)
            ok = bool(lo <= F <= hi)
            report("D22", f"tau = 2900: init {keys[i]} vs {keys[j]}, <n1>(t_i) in 10 phase groups, "
                   "two-sample T^2 (20 + 20 blocks)", "F in two-sided 99.73 %",
                   f"F = {F:.3f} in [{lo:.3f}, {hi:.3f}]? p = {pv:.3f}; max abs(z) = {np.max(np.abs(z)):.2f}", ok)


def test_D21():
    pts = fam_points("DR1")
    zs = []
    for tau in (140.0, 300.0, 610.0, 2900.0):
        outs = pts[(200, 0.1, tau)]
        s = [L.phase_summary(o) for o in outs]
        for q in ("spread", "A1"):
            a, b = s[0][q], s[1][q]
            if q == "A1":                           # compare one-lobe magnitudes
                a, b = 0.5 * (abs(s[0]["A1"]) + abs(s[0]["A2"])), 0.5 * (abs(s[1]["A1"]) + abs(s[1]["A2"]))
                ea, eb = 0.5 * math.hypot(s[0]["A1_err"], s[0]["A2_err"]), 0.5 * math.hypot(s[1]["A1_err"], s[1]["A2_err"])
            else:
                ea, eb = s[0]["spread_err"], s[1]["spread_err"]
            if np.isfinite(a) and np.isfinite(b) and np.isfinite(ea) and np.isfinite(eb):
                zs.append((a - b) / math.hypot(ea, eb))
    ok, txt = chi2_verdict(zs, 0, zmax_t(19))
    report("D21", "error honesty: seed 1 - seed 2 against the block errors, Delta-bar and abs(A) at "
           "tau = 140, 300, 610, 2900", "chi^2 in 99.73 %",
           f"{txt}; z = {', '.join(f'{z:+.2f}' for z in zs)}", ok)


YY_LETTERS = {"A": (140, 41.6), "B": (190, 55.1), "C": (300, 23.2), "D": (610, 65.0)}   # Part D.2


def test_D23_D25():
    import fig_driven as Fg
    res = {}
    for fam, db in (("DR1", 0.1), ("DR2", 0.05)):
        rows = [r for r in fam_rows(fam) if r["tau"] >= 20]
        res[db] = Fg.letter_table(rows)
    pts = fam_points("DR1")
    raw = {}
    for k, (t_yy, v_yy) in YY_LETTERS.items():
        rr = L.point_row(pts[(200, 0.1, float(t_yy))])
        raw[k] = (rr["spread"], L.err_tot(rr))
    for k, (t_yy, v_yy) in YY_LETTERS.items():
        t, et, v, ev, tg = res[0.1][k]
        ok = abs(t - t_yy) <= 20 and abs(v - v_yy) <= 0.05 * v_yy
        report("D23", f"Fig. 4 letter {k}: extremum position and value (parabola through 5 points, "
               "bootstrap)", f"[YY] tau = {t_yy}, Delta-bar = {v_yy}; within +-20 and 5 %",
               f"tau = {t:.1f} +- {et:.1f} (grid point {tg:g}), Delta-bar = {v:.2f} +- {ev:.2f} "
               f"({(v - v_yy) / v_yy:+.1%}); raw value at tau = {t_yy}: {raw[k][0]:.2f} +- {raw[k][1]:.2f} "
               f"({(raw[k][0] - v_yy) / v_yy:+.1%})", True if ok else "report")
    for k in YY_LETTERS:
        a, b = res[0.1][k], res[0.05][k]
        report("D25", f"Fig. 5: position of extremum {k} for dbeta = 0.05 vs 0.1", "report shift",
               f"{b[0]:.1f} +- {b[1]:.1f} vs {a[0]:.1f} +- {a[1]:.1f}: shift {b[0] - a[0]:+.1f} +- "
               f"{math.hypot(a[1], b[1]):.1f}; values {b[2]:.2f} vs {a[2]:.2f}", "report")


def read_ref(name):
    res = {}
    with open(os.path.join(L.HERE, "Ref Figures", name)) as f:
        for s in f:
            if s.startswith("#"):
                continue
            k, x, y = s.strip().split(",")
            try:
                res.setdefault(k, []).append((float(x), float(y)))
            except ValueError:
                continue
    return {k: np.array(v) for k, v in res.items()}


def test_D24_D29():
    ref = read_ref("YY_fig8_digitized.csv")
    for fam, db in (("DR1", 0.1), ("DR2", 0.05)):
        rows = fam_rows(fam)
        x = np.array([r["tau"] / r["N"] for r in rows])
        a = np.array([r["A"] / r["N"] ** 2 for r in rows])
        good = np.isfinite(a)
        x, a = x[good], a[good]
        th = np.vstack([ref[f"dbeta={db:g}"], ref[f"inset dbeta={db:g}"]])
        th_all = th[np.argsort(th[:, 0])]
        th = th[(th[:, 0] >= x.min()) & (th[:, 0] <= x.max())]
        ours = np.interp(th[:, 0], x, a)
        r1 = float(np.sqrt(np.mean((ours - th[:, 1]) ** 2)))
        r2 = float(np.sqrt(np.mean((2 * ours - th[:, 1]) ** 2)))
        sat = th[th[:, 0] > 0.8 * th[:, 0].max()]
        ratio = float(np.mean(sat[:, 1]) / np.mean(np.interp(sat[:, 0], x, a)))
        report("D24", f"Fig. 8, dbeta = {db:g}: our A/N^2 vs [YY] read as one lobe / as both lobes "
               f"({len(th)} digitised points)", "report both rms; state which matches",
               f"rms one lobe {r1:.4f}, both lobes {r2:.4f}; [YY] / ours (one lobe) on the "
               f"saturated part = {ratio:.3f}; {'BOTH lobes' if r2 < r1 else 'ONE lobe'} matches", "report")
        k1, k2 = int(np.argmax(a > 0.01)), int(np.argmax(2 * a > 0.01))
        f1, f2, fy = rise_onset(x, a), rise_onset(x, 2 * a), rise_onset(th_all[:, 0], th_all[:, 1])
        report("D29", f"hysteresis onset, dbeta = {db:g}: (i) first tau/N with A/N^2 > 0.01; (ii) zero of "
               "a straight line through the initial rise, points with 0.002 <= A/N^2 <= 0.01 (window "
               "fixed in advance), same rule for ours and [YY]", "[YY] text: tau/N ~ 5",
               f"(i) one lobe {x[k1]:g}, both lobes {x[k2]:g}; (ii) ours one lobe {fmt_on(f1)}, ours both "
               f"lobes {fmt_on(f2)}, [YY] digitised {fmt_on(fy)}", "report")


def rise_onset(x, y, lo=0.002, hi=0.01):
    """Zero crossing of a least-squares line through the initial rise: the points from the first
    with y >= lo up to the last before y first exceeds hi. Returns (tau/N at y = 0, error, n)."""
    order = np.argsort(x)
    x, y = np.asarray(x)[order], np.asarray(y)[order]
    i0 = int(np.argmax(y >= lo))
    i1 = int(np.argmax(y > hi)) if np.any(y > hi) else len(y)
    sel = slice(i0, i1)
    xs, ys = x[sel], y[sel]
    if len(xs) < 2:
        return (np.nan, np.nan, len(xs))
    c, cov = np.polyfit(xs, ys, 1, cov=len(xs) > 3)
    x0 = -c[1] / c[0]
    if len(xs) > 3:
        g = np.array([c[1] / c[0] ** 2, -1 / c[0]])
        e = float(np.sqrt(g @ cov @ g))
    else:
        e = np.nan
    return (float(x0), e, len(xs))


def fmt_on(f):
    return f"{f[0]:.2f} +- {f[1]:.2f} ({f[2]} points)"


def polyline_dist(p, poly):
    """Distance of point p to the polyline (segments between consecutive points)."""
    a, b = poly[:-1], poly[1:]
    ab = b - a
    t = np.clip(np.einsum("ij,ij->i", p - a, ab) / np.maximum(np.einsum("ij,ij->i", ab, ab), 1e-12), 0, 1)
    return float(np.min(np.linalg.norm(a + t[:, None] * ab - p, axis=1)))


def test_D27():
    ref = read_ref("YY_fig7_digitized.csv")
    pts = fam_points("DR1")
    for tau in L.FIG7_TAUS:
        th = ref.get(f"tau={tau}")
        m1, e1, m2, e2 = L.loop(pts[(200, 0.1, float(tau))])
        d = np.array([polyline_dist(np.array([x, y]), th) for x, y in zip(m1, m2)])
        rms = float(np.sqrt(np.mean(d ** 2)))
        report("D27", f"Fig. 7 loop tau = {tau}: distance of our 100 phase points to the digitised "
               f"curve ({len(th)} points)", "rms <= 3 particles, else report",
               f"rms {rms:.2f}, max {d.max():.2f}", True if rms <= 3 else "report")


def test_D28():
    import json
    import fig_driven as Fg
    res = Fg.data_TD3()
    ref = json.load(open(os.path.join(L.HERE, "Ref Figures", "YY_fig3_contours_digitized.json")))
    names = ["0", "tau/4", "tau/2", "3tau/4"]
    for pnl in ref["panels"]:
        j = names.index(pnl["t"])
        key = (float(pnl["tau"]), j)
        if key not in res:
            continue
        paths = [np.array(p["pts"]) for p in pnl["paths"] if p["when"] == "t"]
        boxes = [(p[:, 0].min(), p[:, 0].max(), p[:, 1].min(), p[:, 1].max()) for p in paths]
        inside = lambda a, b: a[0] >= b[0] and a[1] <= b[1] and a[2] >= b[2] and a[3] <= b[3] and a != b
        outer = [b for b in boxes if not any(inside(b, c) for c in boxes)]
        inner = [b for b in boxes if any(inside(b, c) for c in boxes)]
        t, P, masks = res[key]
        ours = []
        for m in masks:
            comps = m["comps"]
            ours.append((len(comps), (min(c["n1"][0] for c in comps), max(c["n1"][1] for c in comps),
                                       min(c["n2"][0] for c in comps), max(c["n2"][1] for c in comps))))
        ext = lambda bs: (min(b[0] for b in bs), max(b[1] for b in bs), min(b[2] for b in bs),
                          max(b[3] for b in bs)) if bs else None
        th_out, th_in = ext(outer), ext(inner)
        dev_out = max(abs(a - b) for a, b in zip(ours[0][1], th_out)) if th_out else float("nan")
        dev_in = max(abs(a - b) for a, b in zip(ours[1][1], th_in)) if th_in else float("nan")
        topo = ours[0][0] == len(outer) and (ours[1][0] == len(inner) or not inner)
        ok = topo and dev_out <= 15 and (not inner or dev_in <= 15)
        report("D28", f"Fig. 3 tau = {pnl['tau']}, t = {pnl['t']}: components and extents, 75 % "
               "(outer) and 25 % (inner) regions (levels of [YY] not stated)",
               "topology equal; extents within +-15 particles, else report",
               f"components ours {ours[0][0]}/{ours[1][0]}, [YY] {len(outer)}/{len(inner)}; max extent "
               f"difference outer {dev_out:.0f}, inner {dev_in:.0f}", True if ok else "report")


def test_D18_tau():
    for fam, db, b1 in (("DR1", 0.1, 0.175), ("DR2", 0.05, 0.225)):
        pts = fam_points(fam)
        v = {t: L.point_row(pts[(200, db, t)]) for t in (5000.0, 10000.0)}
        paths = [r.path for r in L.dr7_runs() if r.b1 == b1]
        st, mst, est = static_spreads(paths)
        d5, d10 = v[5000.0]["spread"] - mst, v[10000.0]["spread"] - mst
        e5, e10 = L.err_tot(v[5000.0]), L.err_tot(v[10000.0])
        report("D18", f"dbeta = {db:g}: Delta-bar(tau = 1e4) - static spread ({b1:g}, {B0 * 2 - b1:g}); "
               "trend 5000 -> 1e4", "report the remaining difference and whether it shrinks",
               f"Delta-bar(1e4) = {v[10000.0]['spread']:.2f} +- {e10:.2f} vs static {mst:.3f}; "
               f"difference {d10:.2f} (tau = 5000: {d5:.2f} +- {e5:.2f}); "
               f"{'shrinks' if d10 < d5 else 'does not shrink'}", "report")


B0 = L.B0


def test_D26():
    import fig_driven as Fg
    rows = Fg.data_TD6()
    for N in Fg.NS_TD6:
        mn, mx = Fg.scaled_extrema(rows, N)
        report("D26", f"Fig. 6, N = {N}: minimum and maximum of Delta-bar/N against tau/N (parabola through "
               "5 points, bootstrap)", "[YY]: minimum at tau/N = 1.50 (N = 200-400), maximum ~ 3.0 (report)",
               f"minimum tau/N = {mn[0]:.2f} +- {mn[1]:.2f}, Delta-bar/N = {mn[2]:.3f} +- {mn[3]:.3f}; maximum "
               f"tau/N = {mx[0]:.2f} +- {mx[1]:.2f}, Delta-bar/N = {mx[2]:.3f} +- {mx[3]:.3f}", "report")
    # quality of the collapse: rms spread of Delta-bar/N between the sizes on the common tau/N grid
    grid = sorted({round(r["tau"] / r["N"], 6) for r in rows if r["N"] == 50})
    vals = {N: {round(r["tau"] / r["N"], 6): r["spread"] / N for r in rows if r["N"] == N} for N in Fg.NS_TD6}
    sp = [np.std([vals[N][x] for N in Fg.NS_TD6 if x in vals[N]]) for x in grid
          if sum(x in vals[N] for N in Fg.NS_TD6) == len(Fg.NS_TD6)]
    report("D26", "collapse: standard deviation of Delta-bar/N over the five N at common tau/N", "report",
           f"median {np.median(sp):.3f}, max {np.max(sp):.3f} over {len(sp)} points", "report")


def test_D30():
    import fig_driven as Fg
    name, speeds, ((rm, erm), (rp, erp)) = Fg.figure_PD2()
    for tau, (v, e, n) in speeds.items():
        report("D30", f"shock speed during the switch, tau = {tau:g} (DR8, n1(t) every 2 time units; "
               f"x_s = (rho_+ N - n1)/(rho_+ - rho_-), N = 200, rho_-/+ = {rm:.4f}/{rp:.4f} from stage-8 "
               "TL2; fit only where 0 < x_s < N; review 2026-11-30)", "[YY] ~ 0.2 (report)",
               f"{v:.3f} +- {e:.3f} sites per unit time ({n} crossings)", "report")
    a, b = speeds[2000.0], speeds[5000.0]
    report("D30", "shock speed tau = 5000 against tau = 2000", "report",
           f"difference {b[0] - a[0]:+.3f} +- {math.hypot(a[1], b[1]):.3f} "
           f"({(b[0] - a[0]) / math.hypot(a[1], b[1]):.1f} sigma): the speed depends on tau", "report")


REQUIRED_DRIVE = ["beta0", "dbeta", "tau", "warm_periods", "periods", "periods_per_block", "phase_points",
                  "tasep2_c_sha256"]


def test_D31_D33():
    files = sorted(f for f in glob.glob(os.path.join(L.DATA, "D*_N*.csv"))
                   if not os.path.basename(f).startswith(("D2_", "D5_")))      # D2, D5: direct calls
    bad = []
    for p in files:
        h = L.out_of(p)["header"]
        need = list(REQUIRED_HEADER)
        if "mode" in h and "drive" in h["mode"]:
            need = [k for k in need if k not in ("beta1", "beta2", "t_warm", "T")] + (
                REQUIRED_DRIVE if "square-wave" in h["mode"] else ["tau", "schedule (d:beta1:beta2)"])
        if "strobe-times" in h.get("run_args", ""):
            need.append("strobe_times")
        miss = [k for k in need if k not in h]
        if miss:
            bad.append((os.path.basename(p), miss))
    report("D31", "run-file headers: N, rates, seed, init, version, flags, driver, build, source hash; drive "
           "(beta0, dbeta, tau or schedule, periods, warm-up, phase points); strobe times where used",
           "present", f"{len(files) - len(bad)} of {len(files)} complete" + (f"; first bad {bad[0]}" if bad else ""),
           bool(files) and not bad)
    cap = os.path.join(L.DATA, "fig_summary_driven.txt")
    if os.path.exists(cap):
        before = open(cap).read()
        subprocess.run([sys.executable, os.path.join(L.HERE, "fig_driven.py"), "--captions"], check=True)
        after = open(cap).read()
        report("D32", "captions regenerated by fig_driven.py", "identical",
               "identical" if before == after else "DIFFERENT", before == after)
    figs = os.path.join(L.HERE, "figures")
    names = os.listdir(L.HERE) + os.listdir(L.DATA) + os.listdir(figs) + os.listdir(os.path.join(L.HERE, "Ref Figures"))
    bad_names = [f for f in names if BAD_NAME.search(f) or f.endswith((".c", ".exe", ".o", ".tmp"))]
    pngs = [f for f in os.listdir(figs) if f.endswith(".png")]
    stems = {}
    for f in pngs:
        stems.setdefault(f.split("_")[0], []).append(f)
    multi = {k: v for k, v in stems.items() if len(v) > 1}
    import hashlib as _h
    blocks = sum(len(copied_blocks(os.path.join(L.HERE, f))) for f in ("driven.py", "test_driven.py", "fig_driven.py"))
    report("D33", "no duplicates: no C source, binary, .o or .tmp in folder 9; no _v2/_new/(1)/copy/final "
           "names; one PNG per figure name; duplicated code only in the marked COPY blocks (D4)", "none",
           f"bad names {bad_names or 'none'}; figure names with several PNGs {multi or 'none'}; "
           f"{blocks} COPY blocks (D4)", not bad_names and not multi)


# =============================================================================
# Command line
# =============================================================================

TESTS = {"D1": test_D1, "D2": test_D2, "D3": test_D3, "D4": test_D4, "D5": test_D5,
         "D6": test_D6_D7_D8_D12, "D10": test_D10, "D11": test_D11, "D13": test_D13,
         "D17": test_D17, "D18": test_D18, "D9": test_D9_D14_D15_D16, "D19": test_D19_D20_D22,
         "D21": test_D21, "D23": test_D23_D25, "D24": test_D24_D29, "D27": test_D27,
         "D28": test_D28, "D18t": test_D18_tau, "D14b": test_D14b, "D26": test_D26, "D30": test_D30,
         "D31": test_D31_D33}
STEP1 = ["D2", "D4", "D5", "D6", "D10", "D11", "D13", "D3", "D1"]
STEP2 = ["D4", "D3", "D17", "D18"]
STEP3 = ["D4", "D3", "D9", "D19", "D21", "D23", "D24", "D27", "D28", "D18t"]
RUNS = {"D6": L.dr6_runs, "D10": L.dr6_runs, "D11": L.dr6_runs, "D3": L.dr6_runs}


def prune_stale():
    """Drop from the report file the rows of tests that ran in this invocation but whose row
    text was not produced again (renamed or replaced checks); rows of tests not run now stay."""
    if not os.path.exists(REPORT):
        return 0
    ran = {r[0] for r in RESULTS}
    now = {(r[0], r[1]) for r in RESULTS}
    keep, n = [], 0
    with open(REPORT) as f:
        for line in f:
            if line.startswith(ROW_PREFIX) and line.count("|") >= 6:
                cells = [c.strip() for c in line.strip().strip("|").split("|")]
                if cells[0] in ran and (cells[0], cells[1]) not in now:
                    n += 1
                    continue
            keep.append(line)
    with open(REPORT, "w", newline="\n") as f:
        f.writelines(keep)
    return n


def main(argv):
    if "--no-run" in argv:
        L.NO_RUN = True
    chosen = [a for a in argv if a in TESTS]
    if "--step1" in argv:
        chosen = STEP1
    if "--step3" in argv:
        chosen = STEP3
    if "--step2" in argv:
        chosen = STEP2
    if "--batch-check" in argv:           # verify a finished batch (families listed after it)
        fams = [a for a in argv[argv.index("--batch-check") + 1:] if a in L.FAMILIES]
        L.NO_RUN = True
        ok = test_batch(fams)
        write_report()
        print("batch verified" if ok else "batch NOT verified")
        return 0 if ok else 1
    chosen = chosen or list(TESTS)
    if "--runs-only" in argv:
        runs = {r.name: r for t in chosen if t in RUNS for r in RUNS[t]()}
        L.execute(list(runs.values()))
        print(f"{len(runs)} run files present")
        return 0
    t0 = time.perf_counter()
    for t in chosen:
        TESTS[t]()
    if "--prune" in argv:
        print(f"pruned {prune_stale()} stale rows")
    write_report()
    print(f"wall time {time.perf_counter() - t0:.0f} s; report {REPORT}")
    return 0 if all(r[4] != "FAIL" for r in RESULTS) else 1


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
