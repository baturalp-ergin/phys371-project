"""test_cround.py - stage 13 tests (CROUND_2SPECIES.md Part E): G1-G14, K1, K2 now (step 1); H, K3, K4 later.

  python test_cround.py              all tests of step 1
  python test_cround.py G2 G6        only these
  python test_cround.py S            sensitivity demonstrations (scratch builds in the system temp folder)

The v1.1 binaries for G2 are built from the committed v1.1 sources (git HEAD) into the system temp folder
(tasep2_v11/); they are never kept in the repository. Writes data/test_report_cround.md.
Run with python.org Python 3.12 (project rules section 3).
"""

import math
import os

for _v in ("OMP_NUM_THREADS", "MKL_NUM_THREADS", "OPENBLAS_NUM_THREADS"):
    os.environ.setdefault(_v, "1")

import ast
import glob
import re
import subprocess
import sys
import tempfile
import time
from concurrent.futures import ThreadPoolExecutor

import numpy as np

import cround as C

HERE = os.path.dirname(os.path.abspath(__file__))
DATA = C.DATA
STAGE6 = C.STAGE6
PLAIN_C = os.path.join(HERE, "..", "-- Plain Codes", "tasep2.c")
MT_DIR = os.path.join(HERE, "..", "Mersenne Twister")
TMP = os.path.join(tempfile.gettempdir(), "tasep2_v11")           # v1.1 binaries and scratch builds
SCR = os.path.join(tempfile.gettempdir(), "cround_scratch")       # scratch runs
V11 = os.path.join(TMP, "tasep2_v11.exe")
V11_PLAIN = os.path.join(TMP, "tasep2_plain_v11.exe")
FLAGS = ["-O2", "-std=c11", "-Wall", "-Wextra"]
B0 = 0.275
RESULTS, TIMES = [], {}
WORKERS = 4


def report(name, test, expected, measured, ok, kind="exact"):
    verdict = ok if isinstance(ok, str) else ("pass" if ok else "fail")
    RESULTS.append((name, test, expected, measured, verdict))
    print(f"{name:5s} {verdict:8s} {test} | exp {expected} | meas {measured}", flush=True)


# --------------------------------------------------------------------------- helpers

def raw_run(exe, args, tag):
    """Run exe with args, output to a scratch file; return the list of lines."""
    os.makedirs(SCR, exist_ok=True)
    path = os.path.join(SCR, tag + ".csv")
    subprocess.run([exe] + [str(a) for a in args] + ["--out", path], check=True,
                   stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
    with open(path) as f:
        return f.read().splitlines()


def parsed(lines, tag):
    """read_output of lines (written to a scratch file)."""
    path = os.path.join(SCR, tag + "_p.csv")
    with open(path, "w", newline="\n") as f:
        f.write("\n".join(lines) + "\n")
    return C.read_output(path)


CPU = ("cpu_seconds", "events_per_cpu_second")


def norm_all(lines):
    """G2: everything except the program line, the command line and the CPU lines."""
    return [x for x in lines if not x.startswith(("# program", "# command")) and not x.startswith(CPU)]


def body(lines, drop=()):
    """G3/G4: sections only (from the first '# [' on), without CPU lines, without the sections in drop."""
    out, keep, started = [], True, False
    for x in lines:
        if x.startswith("# ["):
            started = True
            keep = not any(x.startswith(f"# [{d}]") for d in drop)
        if started and keep and not x.startswith(CPU):
            out.append(x)
    return out


def first_diff(a, b):
    for i, (x, y) in enumerate(zip(a, b)):
        if x != y:
            return f"line {i}: {x[:50]!r} vs {y[:50]!r}"
    return "lengths %d vs %d" % (len(a), len(b))


def chi2dof(z):
    z = np.asarray(z, float).ravel()
    return float((z ** 2).sum()), z.size


def zvals(kmc, err, ex, min_err=0.0):
    kmc, err, ex = (np.asarray(a, float).ravel() for a in (kmc, err, ex))
    m = err > min_err
    return (kmc[m] - ex[m]) / err[m]


def sc0_file(name):
    return os.path.join(DATA, f"SC0_{name}.csv")


# --------------------------------------------------------------------------- SC0 runs (Part C)

SEED0 = 1300000


def sc0_runs():
    """SC0 (N = 6): list of (name, args). Delta alpha = 0.2 is a STAND-IN for the code test (the E11
    value of A.3 is the step-3 calibration); the drive amplitude of the beta runs is Delta beta = 0.1."""
    runs = []
    s = SEED0
    dens = "--phase-profile --flux".split()
    for tau in (30, 120):
        st = {30: "3,10,17,25", 120: "12,40,70,100"}[tau]
        per = {30: 20000, 120: 5000}[tau]
        runs.append((f"beta_tau{tau}", [6, 1, 1, B0, B0, 1, 0, 0, s, "--drive", B0, 0.1, tau, "--periods", per,
                                        "--blocks", 20, "--strobe-times", st, "--snapshots", 100, 20] + dens))
        s += 1
        h = tau / 2
        sch = f"{h:g}:{B0}:{B0}:{1.2}:{0.8},{h:g}:{B0}:{B0}:{0.8}:{1.2}"
        runs.append((f"alpha_tau{tau}", [6, 1, 1, B0, B0, 1, 0, 0, s, "--schedule", tau, sch, "--periods", per,
                                         "--blocks", 20, "--strobe-times", st, "--snapshots", 100, 20] + dens))
        s += 1
    r, tau = 0.1, 30
    g, red = (1 - r) * tau / 2, r * tau / 2
    sch = f"{g:g}:1:1:1:0,{red:g}:1:1:0:0,{g:g}:1:1:0:1,{red:g}:1:1:0:0"
    runs.append(("bridge_tau30", [6, 1, 1, 1, 1, 1, 0, 0, s, "--schedule", tau, sch, "--periods", 20000,
                                  "--blocks", 20, "--strobe-times", "3,10,17,25"] + dens))
    s += 1
    for k in range(10):
        runs.append((f"static_s{k}", [6, 1, 1, B0, B0, 1, 100, 200000, s + k, "--flux"]))
    s += 10
    runs.append(("static_N200", [200, 1, 1, B0, B0, 1, 100, 20000, s, "--flux"]))
    return runs


def ensure_sc0():
    todo = []
    for name, args in sc0_runs():
        path = sc0_file(name)
        if not os.path.exists(path):
            todo.append((name, args))
    t0 = time.perf_counter()
    with ThreadPoolExecutor(max_workers=WORKERS) as pool:
        list(pool.map(lambda na: C.run_file(na[1], sc0_file(na[0])), todo))
    TIMES["SC0"] = TIMES.get("SC0", 0.0) + time.perf_counter() - t0
    return {name: C.read_output(sc0_file(name)) for name, _ in sc0_runs()}


# --------------------------------------------------------------------------- G1

def build(src, exe, extra=()):
    cmd = ["gcc"] + FLAGS + ['-DTASEP_CFLAGS="-O2 -std=c11 -Wall -Wextra -lm"',
                              "-I" + MT_DIR, "-o", exe, src, os.path.join(STAGE6, "mt19937ar_lib.o"), "-lm"] + list(extra)
    return subprocess.run(cmd, capture_output=True, text=True)


def test_G1():
    os.makedirs(TMP, exist_ok=True)
    msgs = []
    for tag, src in (("teaching", os.path.join(STAGE6, "tasep2.c")), ("compact", PLAIN_C)):
        r = build(src, os.path.join(TMP, f"g1_{tag}.exe"))
        msgs.append(f"{tag}: rc {r.returncode}, {len(r.stderr.splitlines())} diagnostic lines")
        if r.stderr:
            print(r.stderr[:600])
    ok = all(" rc 0, 0 diagnostic" in m for m in msgs)
    report("G1", "teaching and compact v1.2 build with -Wall -Wextra", "no warnings", "; ".join(msgs), ok)


# --------------------------------------------------------------------------- G2

def g2_cases():
    d = ("--drive", B0, 0.1)
    return {
        "static_N200_R1": [200, 1, 1, B0, B0, 1, 1000, 100000, 11, "--series", 500, "--cond"],
        "square_N6": [6, 1, 1, 0, 0, 1, 0, 0, 12, *d, 30, "--periods", 400, "--blocks", 20, "--cond",
                      "--strobe-times", "3,17", "--profile-blocks", 8],
        "square_N200": [200, 1, 1, 0, 0, 1, 0, 0, 13, *d, 400, "--periods", 20, "--warm-periods", 2, "--blocks", 4,
                        "--phase-bins", 50],
        "pulse_N200": [200, 1, 1, 0, 0, 1, 0, 0, 14, "--schedule", 1000, "300:0.2675:0.2675,700:0.275:0.275",
                       "--periods", 10, "--warm-periods", 2, "--blocks", 5, "--strobe-times", "150,500"],
        "naive_N6": [6, 1, 1, B0, B0, 1, 10, 20000, 15, "--method", "naive", "--series", 100],
        "naive_drive_N6": [6, 1, 1, 0, 0, 1, 0, 0, 16, *d, 30, "--periods", 200, "--blocks", 20, "--method", "naive"],
    }


def test_G2():
    cases = g2_cases()
    bad, n = [], 0
    for name, args in cases.items():
        for tag, old, new in (("teach", V11, C.EXE), ("compact", V11_PLAIN, C.EXE_PLAIN)):
            a = norm_all(raw_run(old, args, f"g2_{name}_{tag}_v11"))
            b = norm_all(raw_run(new, args, f"g2_{name}_{tag}_v12"))
            n += 1
            if a != b:
                bad.append(f"{name}/{tag}: {first_diff(a, b)}")
    report("G2", f"regression v1.1 vs v1.2, no new options ({len(cases)} cases x teaching and compact = {n} pairs)",
           "bit-identical (program, command, CPU lines excepted)", "differences: " + ("; ".join(bad) or "none"), not bad)


# --------------------------------------------------------------------------- G3, G4

def test_G3():
    bad = []
    for exe_tag, exe in (("teach", C.EXE), ("compact", C.EXE_PLAIN)):
        for meth in ("bkl", "naive"):
            pos = [6, 0.7, 1.3, 0.4, 0.9, 0.6, 0, 0, 21]
            s3 = "15:0.2:0.3,15:0.3:0.2"
            s5 = "15:0.2:0.3:0.7:1.3,15:0.3:0.2:0.7:1.3"
            common = ["--periods", 300, "--blocks", 20, "--strobe-times", "4,20", "--cond", "--method", meth]
            a = body(raw_run(exe, pos + ["--schedule", 30, s3] + common, f"g3_{exe_tag}_{meth}_3"))
            b = body(raw_run(exe, pos + ["--schedule", 30, s5] + common, f"g3_{exe_tag}_{meth}_5"))
            if a != b:
                bad.append(f"{exe_tag}/{meth}: {first_diff(a, b)}")
    report("G3", "5-field schedule with a = positional alpha vs the 3-field schedule (teaching, compact; bkl, naive)",
           "bit-identical sections", "differences: " + ("; ".join(bad) or "none"), not bad)


def test_G4():
    bad = []
    new_sections = ("snapshots", "phase_profile", "flux")
    for exe_tag, exe in (("teach", C.EXE), ("compact", C.EXE_PLAIN)):
        dr = [6, 1, 1, 0, 0, 1, 0, 0, 22, "--drive", B0, 0.1, 30, "--periods", 400, "--blocks", 20, "--cond",
              "--strobe-times", "3,17", "--profile-blocks", 8]
        a = body(raw_run(exe, dr, f"g4_{exe_tag}_d0"))
        b = raw_run(exe, dr + ["--snapshots", 100, 0, "--phase-profile", "--flux"], f"g4_{exe_tag}_d1")
        present = [s for s in new_sections if any(x.startswith(f"# [{s}]") for x in b)]
        b = body(b, drop=new_sections)
        if a != b or len(present) != 3:
            bad.append(f"{exe_tag} drive: {first_diff(a, b)}; sections {present}")
        st = [200, 1, 1, B0, B0, 1, 1000, 50000, 23, "--series", 300, "--cond"]
        a = body(raw_run(exe, st, f"g4_{exe_tag}_s0"))
        b = raw_run(exe, st + ["--snapshots", 300, 1, "--flux"], f"g4_{exe_tag}_s1")
        present = [s for s in new_sections if any(x.startswith(f"# [{s}]") for x in b)]
        b = body(b, drop=new_sections)
        if a != b or len(present) != 2:
            bad.append(f"{exe_tag} steady: {first_diff(a, b)}; sections {present}")
    refused = []
    for exe in (C.EXE, C.EXE_PLAIN):                                 # B.2: K M N > 4e8 characters is a usage error
        r = subprocess.run([exe, "200", "1", "1", str(B0), str(B0), "1", "0", "0", "1", "--drive", str(B0), "0.1", "100",
                            "--periods", "20000", "--blocks", "20", "--snapshots", "2000", "0", "--out", os.devnull],
                           capture_output=True, text=True)
        refused.append(r.returncode == 1 and "exceeds" in r.stderr)
    if not all(refused):
        bad.append("size check did not refuse K M N = 8e9")
    report("G4", "--snapshots, --phase-profile, --flux on: pre-existing sections (drive N = 6, steady N = 200); "
           "K M N > 4e8 refused", "bit-identical; refused", "differences: " + ("; ".join(bad) or "none")
           + f"; refusals {sum(refused)}/2", not bad)


# --------------------------------------------------------------------------- G6, G7, G8

def count_config(cfgs):
    return (np.array([c.count("1") for c in cfgs]), np.array([c.count("2") for c in cfgs]))


def g6_check(exe, tag="g6"):
    """Steady mode: n1, n2 from each snapshot string = series point at the same instant = t,n1,n2 columns."""
    args = [200, 1, 1, B0, B0, 1, 100, 5000, 24, "--series", 400, "--snapshots", 400, 0]
    o = parsed(raw_run(exe, args, tag), tag)
    t, n1, n2, cfgs = C.snapshots(o)
    s = C.table(o, "series")
    c1, c2 = count_config(cfgs)
    ok_str = np.array_equal(c1, n1) and np.array_equal(c2, n2)
    ok_ser = (len(t) == len(s) and np.array_equal(t, s[:, 0]) and np.array_equal(n1, s[:, 1].astype(int))
              and np.array_equal(n2, s[:, 2].astype(int)))
    return ok_str, ok_ser, len(t)


def test_G6():
    msgs, ok = [], True
    for tag, exe in (("teach", C.EXE), ("compact", C.EXE_PLAIN)):
        a, b, n = g6_check(exe, f"g6_{tag}")
        ok &= a and b
        msgs.append(f"{tag}: {n} instants, strings=columns {a}, snapshots=series {b}")
    # drive mode: strings vs columns too (not the spec's series check; cheap)
    return report("G6", "steady N = 200: n1, n2 counted from each snapshot string = the [series] point at the same "
                  "instant = the t,n1,n2 columns", "all equal", "; ".join(msgs), ok)


def g78_runs(exe, tag):
    runs = {
        "sq": [20, 1, 1, 0, 0, 1, 0, 0, 31, "--drive", B0, 0.1, 100, "--periods", 200, "--blocks", 20,
               "--warm-periods", 5, "--phase-profile", "--snapshots", 100, 0],
        "sch": [20, 1, 1, 0, 0, 1, 0, 0, 32, "--schedule", 100,
                "33:0.2:0.3:1:1,40:0.3:0.25:0.9:1.1,27:0.25:0.2:1.1:0.9", "--periods", 200, "--blocks", 20,
                "--warm-periods", 5, "--phase-profile", "--snapshots", 100, 0],
    }
    return {k: parsed(raw_run(exe, a, f"g78_{tag}_{k}"), f"g78_{tag}_{k}") for k, a in runs.items()}


def test_G7_G8():
    d7, d8, msgs7, msgs8, ok7, ok8 = 0.0, 0.0, [], [], True, True
    for tag, exe in (("teach", C.EXE), ("compact", C.EXE_PLAIN)):
        for k, o in g78_runs(exe, tag).items():
            r1, e1, r2, e2, tj = C.phase_profile(o)
            ph = C.table(o, "phase")                              # i,t,n1,n1_err,n2,n2_err,...
            err7 = max(np.abs(r1.sum(axis=1) - ph[:, 2]).max(), np.abs(r2.sum(axis=1) - ph[:, 4]).max())
            t, n1, n2, cfgs = C.snapshots(o)
            K, N = r1.shape
            arr = np.array([[int(ch) for ch in c] for c in cfgs])           # (K * M, N)
            M = len(cfgs) // K
            arr = arr.reshape(M, K, N)                                       # period-major, time-ordered
            m1 = (arr == 1).mean(axis=0)
            m2 = (arr == 2).mean(axis=0)
            err8 = max(np.abs(m1 - r1).max(), np.abs(m2 - r2).max())
            d7, d8 = max(d7, err7), max(d8, err8)
            ok7 &= err7 <= 1e-12
            ok8 &= err8 <= 1e-12 and M == 200
            msgs7.append(f"{tag}/{k} {err7:.1e}")
            msgs8.append(f"{tag}/{k} {err8:.1e} (M = {M})")
    report("G7", "sum_i rho_s(i, t_j) = stroboscopic <n_s>(t_j) of [phase] (square wave and 3-piece schedule, N = 20)",
           "<= 1e-12", f"max abs difference {d7:.1e}; " + "; ".join(msgs7), ok7)
    report("G8", "drive, M = all: mean of the snapshots at phase j = [phase_profile] at j (same runs)",
           "<= 1e-12", f"max abs difference {d8:.1e}; " + "; ".join(msgs8), ok8)
    # M = 5 subset: count, instants, equality with the first 5 periods of the M = all run
    msg, ok = [], True
    for k, a in (("sq", [20, 1, 1, 0, 0, 1, 0, 0, 31, "--drive", B0, 0.1, 100, "--periods", 200, "--blocks", 20,
                         "--warm-periods", 5, "--snapshots", 100, 5]),):
        o = parsed(raw_run(C.EXE, a, "g8_m5"), "g8_m5")
        t, n1, n2, cfgs = C.snapshots(o)
        j = np.arange(len(t)) % 100
        per = np.arange(len(t)) // 100
        want = (per + 5) * 100.0 + j * 100.0 / 100                  # absolute t: 5 warm-up periods first
        ok = len(t) == 500 and np.allclose(t, want, rtol=0, atol=1e-9)
        msg.append(f"{len(t)} snapshots, t = per * tau + j tau/K")
    report("G8b", "--snapshots 100 5 (drive): 5 measured periods, phase-locked instants", "500 records, t = (W + p) tau + j tau/K (W = 5 warm-up periods)",
           "; ".join(msg), ok)


# --------------------------------------------------------------------------- G14

def test_G14():
    msgs, ok = [], True
    for name, f in (("N6 static", sc0_file("static_s0")), ("N200 static", sc0_file("static_N200"))):
        o = C.read_output(f)
        fl = C.flux(o)
        T = float(o["header"]["T"])
        sum_in1 = sum(v[1] for v in fl.values())
        J = [float(r[1]) for r in o["current"][1] if r[0] == "J1_entry"][0]
        rel = abs(sum_in1 / T - J) / J
        ok &= rel <= 1e-12
        msgs.append(f"{name}: sum in1 / T = {sum_in1 / T:.12g}, J1_entry = {J:.12g}, rel {rel:.1e}")
    report("G14", "sum over states of in1 counts / T = J1 entry current of [current]", "1e-12 relative",
           "; ".join(msgs), ok)


# --------------------------------------------------------------------------- G13

def divergence_counts(fl, N):
    """Net count balance per cell: inflow - outflow of the boundary events (the bulk events keep (n1, n2))."""
    a = {name: np.zeros((N + 2, N + 2)) for name in ("in1", "out1", "in2", "out2")}
    for (n1, n2), (t, i1, o1, i2, o2) in fl.items():
        a["in1"][n1, n2], a["out1"][n1, n2], a["in2"][n1, n2], a["out2"][n1, n2] = i1, o1, i2, o2
    div = np.zeros((N + 1, N + 1))
    for n1 in range(N + 1):
        for n2 in range(N + 1 - n1):
            inflow = (a["in1"][n1 - 1, n2] if n1 > 0 else 0) + a["out1"][n1 + 1, n2] \
                     + (a["in2"][n1, n2 - 1] if n2 > 0 else 0) + a["out2"][n1, n2 + 1]
            out = a["in1"][n1, n2] + a["out1"][n1, n2] + a["in2"][n1, n2] + a["out2"][n1, n2]
            div[n1, n2] = inflow - out
    tot = {n: sum(v[1 + k] for v in fl.values()) for k, n in enumerate(("in1", "out1", "in2", "out2"))}
    return div, a


def g13_check(files):
    out = []
    for name, f in files:
        o = C.read_output(f)
        fl = C.flux(o)
        N = int(o["header"]["N"])
        div, a = divergence_counts(fl, N)
        cnt = sum(a[k] for k in a)
        sig = np.sqrt(np.maximum(cnt, 1.0))
        visited = np.array([[(n1, n2) in fl for n2 in range(N + 1)] for n1 in range(N + 1)])
        exact_bound = np.abs(div[visited]).max() <= 1.0                       # telescoping: final - initial cell
        frac3 = float((np.abs(div[visited]) <= 3 * sig[:N + 1, :N + 1][visited]).mean())
        out.append((name, visited.sum(), np.abs(div[visited]).max(), frac3, exact_bound))
    return out


def test_G13():
    files = [("N6 static", sc0_file("static_s0")), ("N200 static", sc0_file("static_N200"))]
    res = g13_check(files)
    ok = all(r[4] and r[3] >= 0.99 for r in res)
    msg = "; ".join(f"{n}: {c} states, max |div| = {m:g} counts, within 3 sigma {f * 100:.1f} %, |div| <= 1 {b}"
                    for n, c, m, f, b in res)
    report("G13", "flux stationarity: divergence at every state = 0 (also the exact bound |div| <= 1 count)",
           ">= 99 % of states within 3 sigma", msg, ok, kind="sanity")


# --------------------------------------------------------------------------- G9, G10, G11 (exact Floquet)

def pieces_of(name):
    r, tau = 0.1, 30
    g, red = (1 - r) * tau / 2, r * tau / 2
    tbl = {
        "beta_tau30": [(15, B0 - 0.1, B0 + 0.1, 1, 1), (15, B0 + 0.1, B0 - 0.1, 1, 1)],
        "beta_tau120": [(60, B0 - 0.1, B0 + 0.1, 1, 1), (60, B0 + 0.1, B0 - 0.1, 1, 1)],
        "alpha_tau30": [(15, B0, B0, 1.2, 0.8), (15, B0, B0, 0.8, 1.2)],
        "alpha_tau120": [(60, B0, B0, 1.2, 0.8), (60, B0, B0, 0.8, 1.2)],
        "bridge_tau30": [(g, 1, 1, 1, 0), (red, 1, 1, 0, 0), (g, 1, 1, 0, 1), (red, 1, 1, 0, 0)],
    }
    return tbl[name]


_FQ = {}


def floquet_of(name, times):
    key = (name, tuple(times))
    if key not in _FQ:
        _FQ[key] = C.floquet_alpha(6, pieces_of(name), times)
    return _FQ[key]


def kmc_vs_exact_phase(name, o):
    """[phase] stroboscopic n1, n2 vs exact: z values."""
    ph = C.table(o, "phase")
    tau = float(o["header"]["tau"])
    t = tau * np.arange(100) / 100
    fq = floquet_of(name, t)
    e1, e2 = C.mean_numbers(fq["P_t"], 6)
    return np.concatenate([zvals(ph[:, 2], ph[:, 3], e1), zvals(ph[:, 4], ph[:, 5], e2)])


def kmc_vs_exact_strobe(name, o):
    """[strobe_p] p(n1, n2) at the strobe times vs exact: z values (cells with expected count >= 50), dof."""
    cols, rows = o["strobe_p"]
    tau = float(o["header"]["tau"])
    periods = int(o["header"]["periods"])
    tj = sorted({float(r[1]) for r in rows})
    fq = floquet_of(name, tj)
    z, ncell = [], 0
    p_by_t = {t: C.cell_probabilities(fq["P_t"][k], 6) for k, t in enumerate(tj)}
    for r in rows:
        t, n1, n2, cnt, p, err = float(r[1]), int(r[2]), int(r[3]), float(r[4]), float(r[5]), float(r[6])
        pe = p_by_t[t][n1, n2]
        if pe * periods >= 50 and err > 0:
            z.append((p - pe) / err)
    return np.array(z)


def g9_values(o, name):
    zp = kmc_vs_exact_phase(name, o)
    zs = kmc_vs_exact_strobe(name, o)
    return zp, zs


def test_G9(runs=None, label="G9", exe_tag="", names=("alpha_tau30", "alpha_tau120"), expect_fail=False):
    runs = runs or ensure_sc0()
    msgs, ok = [], True
    for name in names:
        zp, zs = g9_values(runs[name], name)
        c1, d1 = chi2dof(zp)
        c2, d2 = chi2dof(zs)
        good = c1 / d1 <= 2 and c2 / d2 <= 2
        ok &= good
        msgs.append(f"{name}: <n_k>(t_i) chi2/dof {c1 / d1:.2f} ({d1}, max |z| {np.abs(zp).max():.1f}), "
                    f"strobe p {c2 / d2:.2f} ({d2}, max |z| {np.abs(zs).max():.1f})")
    report(label, "N = 6 alpha-drive: strobe p(n1,n2) and <n_k>(t_i) vs exact Floquet of the alpha schedule" + exe_tag,
           "chi2/dof <= 2", "; ".join(msgs), ok if not expect_fail else ok, kind="xcheck")
    return ok


def test_G10():
    runs = ensure_sc0()
    msgs, ok = [], True
    for name in ("beta_tau30", "beta_tau120", "alpha_tau30", "alpha_tau120"):
        o = runs[name]
        r1, e1, r2, e2, tj = C.phase_profile(o)
        tau = float(o["header"]["tau"])
        t = tau * np.arange(100) / 100
        fq = floquet_of(name, t)
        x1, x2 = C.site_profiles(fq["P_t"], 6)
        z = np.concatenate([zvals(r1, e1, x1), zvals(r2, e2, x2)])
        c, d = chi2dof(z)
        ok &= c / d <= 2
        msgs.append(f"{name}: chi2/dof {c / d:.2f} ({d} values)")
    report("G10", "N = 6 phase profiles (beta-drive and alpha-drive, tau = 30, 120) vs exact Floquet profiles",
           "chi2/dof <= 2", "; ".join(msgs), ok, kind="xcheck")


def test_G11():
    runs = ensure_sc0()
    name = "bridge_tau30"
    o = runs[name]
    zp, zs = g9_values(o, name)
    r1, e1, r2, e2, tj = C.phase_profile(o)
    fq = floquet_of(name, 30.0 * np.arange(100) / 100)
    x1, x2 = C.site_profiles(fq["P_t"], 6)
    zq = np.concatenate([zvals(r1, e1, x1), zvals(r2, e2, x2)])
    out = []
    ok = True
    for lab, z in (("<n_k>(t_i)", zp), ("strobe p", zs), ("profiles", zq)):
        c, d = chi2dof(z)
        ok &= c / d <= 2
        out.append(f"{lab} {c / d:.2f} ({d})")
    report("G11", "N = 6 bridge schedule (4 pieces, alpha = 0 pieces, r = 0.1, tau = 30) vs exact Floquet",
           "chi2/dof <= 2", "chi2/dof " + "; ".join(out), ok, kind="xcheck")


def test_G9n():
    """B.1 check: the naive method (uniformization with the current piece's r_max) stays exact when alpha changes."""
    msgs, ok = [], True
    for name in ("alpha_tau30", "bridge_tau30"):
        args = dict(sc0_runs())[name]
        if "--snapshots" in args:
            k = args.index("--snapshots")
            del args[k:k + 3]                                   # --snapshots K M
        args = [a for a in args if a not in ("--flux", "--phase-profile")]
        i = args.index("--periods")
        args[i + 1] = 10000
        o = parsed(raw_run(C.EXE, args + ["--method", "naive"], f"g9n_{name}"), f"g9n_{name}")
        zp, zs = g9_values(o, name)
        c1, d1 = chi2dof(zp)
        c2, d2 = chi2dof(zs)
        ok &= c1 / d1 <= 2 and c2 / d2 <= 2
        msgs.append(f"{name}: <n_k>(t_i) chi2/dof {c1 / d1:.2f} ({d1}), strobe p {c2 / d2:.2f} ({d2})")
    report("G9n", "naive method with alpha per piece (alpha drive and bridge, N = 6) vs exact Floquet",
           "chi2/dof <= 2", "; ".join(msgs), ok, kind="xcheck")


# --------------------------------------------------------------------------- G12

def g12_values(files, T=None, post_event=False):
    """Counts/T and time/T vs the exact stationary rate x P per cell and event; seed scatter (10 runs)."""
    ex = C.exact2()
    rates = ex.article_rates(B0, B0)
    ref = C.static_flux_expectation(6, rates)
    runs = [C.read_output(f) for f in files]
    T = float(runs[0]["header"]["T"])
    arrs = {k: np.zeros((len(runs), 7, 7)) for k in ("time", "in1", "out1", "in2", "out2")}
    for s, o in enumerate(runs):
        for (n1, n2), v in C.flux(o).items():
            for k, name in enumerate(("time", "in1", "out1", "in2", "out2")):
                arrs[name][s, n1, n2] = v[k] / T
    z, labels = [], []
    for name in ("time", "in1", "out1", "in2", "out2"):
        ex_v = ref["P"] if name == "time" else ref[name]
        mean = arrs[name].mean(axis=0)
        sem = arrs[name].std(axis=0, ddof=1) / np.sqrt(len(runs))
        sel = ex_v * T * 1.0 >= 30                                         # cells with >= 30 expected counts per run
        zz = (mean[sel] - ex_v[sel]) / sem[sel]
        z.append(zz)
        labels.append((name, int(sel.sum())))
    return np.concatenate(z), labels


def test_G12():
    ensure_sc0()
    files = [sc0_file(f"static_s{k}") for k in range(10)]
    z, labels = g12_values(files)
    c, d = chi2dof(z)
    # seed-scatter errors from 10 runs: t(9) inflation, so the expected chi2/dof is 9/7 = 1.29
    report("G12", "N = 6 static flux: counts/T and time/T per (n1, n2) vs exact rate x P (10 seeds, T = 2e5 each)",
           "chi2/dof <= 2", f"chi2/dof {c / d:.2f} ({d} values: " + ", ".join(f"{n} {m}" for n, m in labels) + ")",
           c / d <= 2, kind="xcheck")
    return c / d


# --------------------------------------------------------------------------- K1, K2

def test_K1():
    blocks = []
    for fn_ in ("cround.py", "fig_cround.py"):
        src = open(os.path.join(HERE, fn_), encoding="utf-8").read()
        blocks += re.findall(r'# BEGIN COPY from "([^"]+)" v([\d.]+), function (\w+); do not edit here\n(.*?)\n# END COPY', src, re.S)
    bad = []
    for path, ver, fn, text in blocks:
        orig_src = open(os.path.join(HERE, "..", path), encoding="utf-8").read()
        tree = ast.parse(orig_src)
        lines = orig_src.splitlines()
        orig = None
        for n in tree.body:
            if (isinstance(n, ast.FunctionDef) and n.name == fn) or \
               (isinstance(n, ast.Assign) and any(getattr(t, "id", None) == fn for t in n.targets)):
                orig = "\n".join(lines[n.lineno - 1:n.end_lineno])
        m = re.search(r'^VERSION = "([\d.]+)"', orig_src, re.M)
        if orig != text or (m and m.group(1) != ver):
            bad.append(fn)
    report("K1", f"copied blocks byte-identical to their named sources ({len(blocks)} blocks of cround.py, fig_cround.py)",
           "identical", f"differences: {bad or 'none'}", not bad and len(blocks) > 0, kind="exact")


def test_K2():
    runs = ensure_sc0()
    sha = C.sha256(C.TASEP2_C)
    bad = []
    for name, args in sc0_runs():
        with open(sc0_file(name)) as f:
            head = [next(f) for _ in range(60)]
        txt = "".join(head)
        need = [f"# tasep2_c_sha256 = {sha}\n", "version 1.2\n", f"# N = {args[0]}\n", f"# seed = {args[8]} ",
                "# run_args = ", "# build = ", "# compile_flags: "]
        if "--schedule" in args:
            need += ["# schedule (d:beta1:beta2:alpha1:alpha2) = ", "# alpha1, alpha2 = per schedule piece"]
        if "--flux" in args:
            need += ["# flux = 1"]
        if "--phase-profile" in args:
            need += ["# phase_profile = 1"]
        if "--snapshots" in args:
            need += ["# snapshots = "]
        miss = [n for n in need if n not in txt]
        if miss:
            bad.append(f"{name}: {miss[:2]}")
    report("K2", f"headers of {len(sc0_runs())} SC0 run files: parameters, schedule with alpha, SHA-256 of tasep2.c v1.2, version",
           "present", f"missing: {bad or 'none'}", not bad, kind="exact")


# --------------------------------------------------------------------------- sensitivity demonstrations

def scratch(patches, tag):
    """Teaching-version scratch build with source patches (list of (old, new)); returns exe path or None."""
    src = open(os.path.join(STAGE6, "tasep2.c"), encoding="utf-8").read()
    for old, new in patches:
        assert src.count(old) == 1, old[:60]
        src = src.replace(old, new)
    os.makedirs(TMP, exist_ok=True)
    path = os.path.join(TMP, f"scratch_{tag}.c")
    with open(path, "w", newline="\n") as f:
        f.write(src)
    exe = os.path.join(TMP, f"scratch_{tag}.exe")
    r = build(path, exe)
    assert r.returncode == 0, r.stderr[:400]
    return exe


def test_S():
    """(1) alpha per piece ignored -> G9 fails; (2) snapshot instant shifted by one event -> G6 fails;
    (3) out1 counted from the post-event state -> G12 and G13 fail."""
    out = []
    # (1)
    exe1 = scratch([("    if (P->has_alpha) {                              /* B.1: entry rates of the piece */\n"
                     "        r->alpha1 = P->piece_a1[g % P->n_pieces];\n"
                     "        r->alpha2 = P->piece_a2[g % P->n_pieces];\n    }\n", "")], "noalpha")
    names = ("alpha_tau30",)
    zs = []
    for name in names:
        args = dict(sc0_runs())[name]
        o = parsed(raw_run(exe1, args, f"s1_{name}"), f"s1_{name}")
        zp, zq = g9_values(o, name)
        zs.append((chi2dof(zp)[0] / chi2dof(zp)[1], chi2dof(zq)[0] / chi2dof(zq)[1]))
    ok1 = zs[0][0] > 2 or zs[0][1] > 2
    out.append(("S1", "alpha per piece ignored in set_piece_rates -> G9", f"chi2/dof {zs[0][0]:.1f} / {zs[0][1]:.1f}", ok1))
    # (2)
    exe2 = scratch([("S->t_warm + S->T * S->snap->k_next / S->snap->K < t1) {",
                     "S->t_warm + S->T * S->snap->k_next / S->snap->K < t0) {")], "shift")
    a, b, n = g6_check(exe2, "s2")
    out.append(("S2", "snapshot instant shifted by one event -> G6", f"strings=columns {a}, snapshots=series {b}, {n} records",
                not (a and b)))
    # (3)
    exe3 = scratch([("if (S->flux && S->on && ev <= EV_OUT2) {", "if (S->flux && S->on && ev <= EV_OUT2 && ev != EV_OUT1) {"),
                    ("    default: apply_bulk(L, S, bond, ev - EV_HOP1, t);                    /* (f) (g) (e) */\n    }\n",
                     "    default: apply_bulk(L, S, bond, ev - EV_HOP1, t);                    /* (f) (g) (e) */\n    }\n"
                     "    if (S->flux && S->on && ev == EV_OUT1) S->fl_cnt[1][(size_t)(S->N + 1) * L->n1 + L->n2]++;\n")], "post")
    fl_files = []
    for k in range(10):
        args = dict(sc0_runs())[f"static_s{k}"]
        p = os.path.join(SCR, f"s3_static_{k}.csv")
        raw_run(exe3, args, f"s3_static_{k}")
        fl_files.append(os.path.join(SCR, f"s3_static_{k}.csv"))
    z, _ = g12_values(fl_files)
    c, d = chi2dof(z)
    args = dict(sc0_runs())["static_N200"]
    raw_run(exe3, args, "s3_N200")
    res = g13_check([("N6", fl_files[0]), ("N200", os.path.join(SCR, "s3_N200.csv"))])
    g13_fail = not all(r[4] and r[3] >= 0.99 for r in res)
    out.append(("S3", "out1 counted from the post-event state -> G12 and G13",
                f"G12 chi2/dof {c / d:.1f}; G13 max |div| " + ", ".join(f"{r[2]:g}" for r in res) + f", fails {g13_fail}",
                c / d > 2 and g13_fail))
    for name, test, meas, ok in out:
        report(name, test, "the test FAILS in the scratch build", meas, ok, kind="sanity")



# --------------------------------------------------------------------------- step 2: H1-H4 (report type)

_TS1 = {}


def ts1():
    if "rows" not in _TS1:
        t0 = time.perf_counter()
        C.execute(C.sc1_runs(), subdir="sc1")
        TIMES["SC1"] = time.perf_counter() - t0
        _TS1["rows"] = C.ts1_rows()
        _TS1["slopes"] = C.ts1_slopes(_TS1["rows"])
    return _TS1["rows"], _TS1["slopes"]


def test_H1():
    t0 = time.perf_counter()
    C.execute(C.h1_runs(), subdir="h1")
    TIMES["H1 runs"] = time.perf_counter() - t0
    xs, xm, n, nsn = C.locator_check()
    d = xs - xm
    r = np.corrcoef(xs, xm)[0, 1]
    report("H1", "locator check, static N = 200, beta = 0.275: x-hat (A.1) vs x(n1) of [FP] C.4 at the same instants",
           "report", f"{n} accepted of {nsn} snapshots ({n_acc_leg(xs, nsn):.0f} % of all); mean(x-hat - x(n1)) = {d.mean():+.1f} sites "
           f"(sem {d.std() / np.sqrt(n):.1f}, snapshots correlated), scatter {d.std():.1f} sites, correlation {r:.2f}", "reported", kind="report")


def n_acc_leg(xs, nsn):
    return 100.0 * len(xs) / nsn


def test_H2():
    rows, slopes = ts1()
    C.write_table_csv(os.path.join(DATA, "TS1_shock_speed.csv"),
                      ["TS1 shock speed against tau, N = 200, beta0 = 0.275 (CROUND A.1, H2), 500 periods x 4 seeds. speed = straight-line fit of x-hat(t) per "
                       "half-period in the window of the phase-averaged x-hat (see test_cround H2); err = larger of sem over fits and over seeds",
                       "old_D30: stage 9 n1-mapping speed; MF front 0.2833 / 0.1321 ([MF] Part F; M42 window mean 0.2766 / 0.1318); FP A_b/Delta rho 0.289 (dbeta 0.1)"],
                      rows, ["dbeta", "tau", "tau_over_N", "speed", "err_fit", "err_seed", "err", "n_fits", "span", "x_min", "x_max",
                             "win_x_lo", "win_x_hi", "accepted", "old_D30", "old_D30_err"])
    lines = []
    for r in rows:
        old = f", old D30 {r['old_D30']:.3f}+-{r['old_D30_err']:.3f}" if np.isfinite(r["old_D30"]) else ""
        lines.append(f"db={r['dbeta']:g} tau={r['tau']}: {r['speed']:.3f}+-{r['err']:.3f} (fit {r['err_fit']:.3f}, seeds {r['err_seed']:.3f}, "
                     f"{r['n_fits']} fits, excursion {r['x_min']:.0f}..{r['x_max']:.0f}){old}")
    st = {}
    for db, taus in ((0.1, (5000, 10000)), (0.05, (10000,))):
        rr = [r for r in rows if r["dbeta"] == db and r["tau"] in taus]
        w = np.array([1 / r["err"] ** 2 for r in rr])
        v = np.array([r["speed"] for r in rr])
        st[db] = (float((w * v).sum() / w.sum()), float(w.sum() ** -0.5))
    steady = "; ".join(f"steady speed db={db:g} (full crossings, weighted mean) {v:.3f}+-{e:.3f}" for db, (v, e) in st.items())
    report("H2", "E7 steady shock speed from the full crossings (tau >= 5000 for db = 0.1; tau = 1e4 for db = 0.05); shorter tau lower (acceleration, H3) "
           "vs MF 0.2833/0.1321, FP 0.289, old D30 0.206/0.278",
           "report", steady + " | " + " | ".join(lines), "reported", kind="report")


def test_H3():
    ts1()
    out = []
    for tau, db in ((5000, 0.1), (10000, 0.1), (10000, 0.05)):
        parts = []
        for lab, lh in (("first 10 %", (0, 0.1)), ("20-50 %", (0.2, 0.5)), ("50-80 %", (0.5, 0.8)), ("last 10 %", (0.9, 1.0))):
            r = C.shock_speed(tau, db, lohi=lh)
            parts.append(f"{lab} {r['speed']:.3f}+-{r['err_fit']:.3f}" if r["win"] else f"{lab} n/a")
        w = C.shock_speed(tau, db)["win"]
        t_lag = 5.0 * w["a"]
        out.append(f"db={db:g} tau={tau}: " + ", ".join(parts) + f"; window starts {t_lag:.0f} after the minimum of x-hat")
    report("H3", "transient: x-hat(t) slope in x-fractions of the crossing vs MF M42 halves 0.2625 / 0.2833 (front 20..180), no front before t = 322",
           "report", " | ".join(out), "reported", kind="report")


def test_H4():
    t0 = time.perf_counter()
    C.execute(C.sc2_runs(), subdir="sc2")
    TIMES["SC2"] = time.perf_counter() - t0
    rows = C.wave_rows()
    cols = ["source", "dbeta", "tau", "species", "site_lo", "site_hi", "n_sites", "speed", "err", "rho_before", "rho_after", "pred", "ratio",
            "pred_static", "t_lo", "t_hi"]
    C.write_table_csv(os.path.join(DATA, "TS2_kinematic_waves.csv"),
                      ["TS2 half-change speeds (CROUND A.2, H4): linear segments of the half-change times t_h(i) (SC2 seed mean = KMC; stage-11 periodic orbit "
                       "MD1/MD2 = MF), change >= 0.15, sites >= 20 from the steepest-gradient shock of the same profile at t_h(i); speed = slope of site against t_h, "
                       "error = sem over 4 seeds (KMC) or the fit (MF); pred = 1 - rho_before - rho_after (species 2: minus), rho_before = profile at the switch, "
                       "rho_after = end of the half-period, both over the segment's sites; pred_static = 1 - 2 rho of the static plateaus"],
                      rows, cols)
    txt = "; ".join(f"{r['source']} db={r['dbeta']:g} tau={r['tau']} rho{r['species']} sites {r['site_lo']}-{r['site_hi']}: measured {r['speed']:+.3f}+-{r['err']:.3f}, "
                    f"predicted {r['pred']:+.3f}, ratio {r['ratio']:.2f}" for r in rows if r["species"])
    miss = [r["source"] for r in rows if not r["species"]]
    report("H4", "E8 half-change speeds (SC2, KMC and stage-11 MF) vs Burgers v = 1 - rho_before - rho_after, every segment",
           "report", txt + (f" | missing: {miss}" if miss else ""), "reported", kind="report")



# --------------------------------------------------------------------------- step 3: H5-H8, K3 (report type except K3)

def fmt_on(f):
    return f"{f[0]:.2f} +- {f[1]:.2f} ({f[2]} points)"


def fmt_l(t):
    return "n/a" if not np.isfinite(t[0]) else f"{t[0]:.0f}+-{t[1]:.0f} (value {t[2]:.1f}+-{t[3]:.1f})"


def test_H5():
    t0 = time.perf_counter()
    C.execute(C.sc3_runs(), subdir="sc3")
    TIMES["SC3"] = time.perf_counter() - t0
    cal = C.calibrate_dalpha()
    csv_rows, parts = [], []
    for db in (0.1, 0.05):
        tgt, da, ach = cal[db]
        rows = C.sc3_table(db)
        tau = [r["tau"] for r in rows]
        sp = [r["spread"] for r in rows]
        er = [r["err"] for r in rows]
        la = C.letters_of(tau, sp, er)
        b = [r for r in C.beta_rows(db) if r["tau"] >= 20]
        lb = C.letters_of([r["tau"] for r in b], [r["spread"] for r in b], [r["err"] for r in b])
        a_ = [r["A"] / 200 ** 2 for r in rows]
        i1a, roa = C.onsets([r["tau_over_N"] for r in rows], a_)
        i1b, rob = C.onsets([r["tau_over_N"] for r in b], [r["A_over_N2"] for r in b])
        for r in rows:
            csv_rows.append({"dbeta_matched": db, "dalpha": C.DALPHA[db], "tau": r["tau"], "tau_over_N": r["tau_over_N"], "seeds": r["seeds"],
                             "spread": r["spread"], "spread_err_b": r["spread_err_b"], "spread_err_s": r["spread_err_s"], "A_one_lobe": r["A"],
                             "A_err_b": r["A_err_b"], "A_err_s": r["A_err_s"], "A_over_N2": r["A"] / 200 ** 2})
        sa = [r["spread"] for r in rows if r["tau"] >= 20]
        parts.append(f"dbeta {db:g}: target MF asymmetry {tgt:.4f}, Delta alpha {'unreachable -> 1.0 (achieved %.4f)' % ach if not np.isfinite(da) else '%.5f' % da}; "
                     f"alpha-drive spread {min(sa):.1f}..{max(sa):.1f} (beta-drive {min(r['spread'] for r in b):.1f}..{max(r['spread'] for r in b):.1f}); "
                     f"letters alpha A {fmt_l(la['A'])}, B {fmt_l(la['B'])}, C {fmt_l(la['C'])}, D {fmt_l(la['D'])} | beta A {fmt_l(lb['A'])}, B {fmt_l(lb['B'])}, "
                     f"C {fmt_l(lb['C'])}, D {fmt_l(lb['D'])}; max A/N^2 alpha {np.nanmax(a_):.4f} (beta {np.nanmax([r['A_over_N2'] for r in b]):.4f}); "
                     f"onset (i) alpha {i1a:.2f} vs beta {i1b:.2f}; onset (ii) alpha {fmt_on(roa) if np.isfinite(roa[0]) else 'not defined (<2 points in 0.002-0.01)'} vs beta {fmt_on(rob)}")
    C.write_table_csv(os.path.join(DATA, "TS3_entry_drive.csv"),
                      ["TS3 alpha drive (SC3): alpha1,2 = 1 +- dalpha s(t), beta = 0.275, N = 200; dalpha from A.3 (0.1: Delta alpha = 1.0, the largest reachable; 0.05: 0.68439); "
                       "spread = Delta-bar, A one lobe = (|A1| + |A2|)/2; errors: blocks, seeds (larger used)"],
                      csv_rows, ["dbeta_matched", "dalpha", "tau", "tau_over_N", "seeds", "spread", "spread_err_b", "spread_err_s", "A_one_lobe", "A_err_b", "A_err_s", "A_over_N2"])
    report("H5", "E11 alpha drive vs beta drive (TD4/TD8 in place): Delta alpha, spread, letters, one-lobe area, D29 onsets", "report", " || ".join(parts), "reported", kind="report")


def test_H6():
    t0 = time.perf_counter()
    C.execute(C.sc4_runs(), subdir="sc4")
    C.execute(C.sc4x_runs(), subdir="sc4x")                    # addendum: delta = 0.1, tau/N = 30..200
    TIMES["SC4"] = time.perf_counter() - t0
    rows = C.sc4_table()
    C.write_table_csv(os.path.join(DATA, "TS4_bridge.csv"),
                      ["TS4 bridge with traffic lights (SC4 + addendum SC4x: delta = 0.1 only, tau/N = 30..200), N = 100, beta = 1, 4 seeds; J = (J1 + J2)/2 exit currents; jam<th> = fraction of snapshots whose expected exits in the last N time units "
                       "(sum of exit rate over the snapshot grid) < th (documented choice); errors = sem over seeds"],
                      rows, ["delta", "r", "tau", "tau_over_N", "J", "J_err", "jam0.5", "jam0.5_err", "jam1", "jam1_err", "jam2", "jam2_err"])
    parts = []
    for delta in (1.0, 0.1):
        for r in (0.0, 0.1):
            rr = [x for x in rows if x["delta"] == delta and x["r"] == r]
            x = [q["tau_over_N"] for q in rr]
            J, JE = np.array([q["J"] for q in rr]), np.array([q["J_err"] for q in rr])
            jam, jamE = np.array([q["jam1"] for q in rr]), np.array([q["jam1_err"] for q in rr])
            oJ = C.optimum(x, J, JE, "max")
            oj = C.optimum(x, jam, np.maximum(jamE, 1e-4), "min")
            parts.append(f"delta {delta:g} r {r:g}: J {J.min():.4f}..{J.max():.4f}, optimum J at tau/N {oJ[0]:.3g}{' (grid edge)' if oJ[4] else '+-%.2g' % oJ[1]} "
                         f"(J {oJ[2]:.4f}+-{oJ[3]:.4f}); jam fraction {jam.min():.3f}..{jam.max():.3f}, minimum at tau/N {oj[0]:.3g}{' (grid edge)' if oj[4] else '+-%.2g' % oj[1]}; "
                         f"jam fraction at tau/N 0.05 / 20: {jam[0]:.3f}+-{jamE[0]:.3f} / {jam[-1]:.3f}+-{jamE[-1]:.3f}")
    report("H6", "E29 bridge: throughput and jam fraction (expected exits in last N time units < 1) vs tau/N, optimum for each (delta, r)", "report", " | ".join(parts), "reported", kind="report")


def test_H7():
    t0 = time.perf_counter()
    C.execute(C.sc5_runs(), subdir="sc5")
    TIMES["SC5"] = time.perf_counter() - t0
    rows = C.sc5_table()
    for r in rows:
        r["lag_err"] = r["phase_err"] / (2 * math.pi) * r["tau"]
        r["snr"] = r["amp"] / r["amp_err"] if r["amp_err"] > 0 else np.nan
    C.write_table_csv(os.path.join(DATA, "TS5_translation.csv"),
                      ["TS5 pulsed initiation (SC5), one species, N = 200, alpha = 0.2 (1 + 0.5 s(t)), beta1 = 1, 4 seeds; J_out(t_j) = beta1 rho1(N, t_j); one-harmonic fit per seed; "
                       "gain = amplitude / quasi-static fundamental amplitude 0.0764; lag = phase of J_out behind sin(wt) (the fundamental of the input), lag_time = phase/2pi tau; errors sem over seeds"],
                      rows, ["tau", "tau_over_N", "J0", "J0_err", "amp", "amp_err", "gain", "gain_err", "phase", "phase_err", "lag_time", "lag_err", "snr"])
    ok = [r for r in rows if r["snr"] > 5]
    txt = "; ".join(f"tau/N {r['tau_over_N']:.3g}: gain {r['gain']:.3f}+-{r['gain_err']:.3f}, lag {r['lag_time']:.0f}+-{r['lag_err']:.0f} (transit 333.3 mod tau = {333.33 % r['tau']:.0f})" for r in ok)
    last = rows[-1]
    report("H7", "E31 J_out amplitude and lag vs tau/N (points with amplitude/error > 5), transit time N/0.6 = 333.3; MF one-species driven not available (not computed)", "report",
           f"{txt} | J0 {last['J0']:.4f}+-{last['J0_err']:.4f} (static 0.16 at alpha0 = 0.2; mean of alpha(1 - alpha) over the square wave = 0.15)", "reported", kind="report")


def test_H8():
    t0 = time.perf_counter()
    C.execute(C.sc6_runs(), subdir="sc6")
    TIMES["SC6"] = time.perf_counter() - t0
    parts, rows = [], []
    for tag, N in (("b0.275_N200", 200), ("b0.275_N50", 50), ("b0.265_N200", 200), ("b0.285_N200", 200)):
        s = C.flux_summary(tag, N)
        m = lambda a: (float(a.mean()), float(a.std(ddof=1) / math.sqrt(len(a))))
        row = {"tag": tag, "N": N, "seeds": s["seeds"]}
        for k in ("leg1", "leg2", "corner", "total", "R"):
            row[k], row[k + "_err"] = m(s[k])
        rows.append(row)
        parts.append(f"{tag}: leg1 {row['leg1']:.2e}+-{row['leg1_err']:.1e}, leg2 {row['leg2']:.2e}+-{row['leg2_err']:.1e}, corner {row['corner']:.2e}+-{row['corner_err']:.1e}, "
                     f"all {row['total']:.1e}; CP measure R = sum(w + w^T)^2/sum(w^2 + (w^T)^2) = {row['R']:.3f}+-{row['R_err']:.3f} (0: antisymmetric, 1: uncorrelated, 2: symmetric)")
    C.write_table_csv(os.path.join(DATA, "TS6_flux_N200.csv"),
                      ["TS6 flux loops (SC6): plaquette curl sums on leg 1 (d = n1 - n2 >= 0.2 N), leg 2 (d <= -0.2 N), corner (|d| < 0.2 N); counter-clockwise; per-seed mean +- sem over 8 seeds, T = 2e6"],
                      rows, ["tag", "N", "seeds", "leg1", "leg1_err", "leg2", "leg2_err", "corner", "corner_err", "total", "total_err", "R", "R_err"])
    report("H8", "E17 circulation along the boomerang legs and the LL corner, CP antisymmetry, beta = 0.265, 0.275, 0.285 (N = 200) and N = 50", "report", " | ".join(parts), "reported", kind="report")


def test_K3():
    d = C.drv_module()
    worst, n = 0.0, 0
    for fam, db, taus, rows_ in (("dr1", 0.1, (140, 300, 610, 2000), C.td_rows(os.path.join(HERE, "..", "9) Two Species Large N Driven", "data", "TD4_spread_N200_db0.1.csv"))),
                                 ("dr2", 0.05, (200, 800, 2000), C.td_rows(os.path.join(HERE, "..", "9) Two Species Large N Driven", "data", "TD8_area_N200.csv")))):
        pts = d.points(getattr(d, fam + "_runs")())
        for tau in taus:
            outs = pts[(200, db, float(tau))]
            ref = [r for r in rows_ if abs(r["tau"] - tau) < 1e-9 and abs(r["dbeta"] - db) < 1e-9][0]
            got = C.sc3_row(outs)
            for a, b in ((got["spread"], ref["spread"]), (got["spread_err_b"], ref["spread_err_blocks"]), (got["spread_err_s"], ref["spread_err_seeds"]),
                         (got["A"], ref["A_one_lobe"]), (got["A_err_b"], ref["A_err_blocks"]), (got["A_err_s"], ref["A_err_seeds"])):
                if np.isfinite(b):
                    worst = max(worst, abs(float(f'{a:.10g}') - b) / max(abs(b), 1e-300))      # TD CSVs print 10 significant digits (fig_driven.write_rows)
                    n += 1
                else:
                    assert not np.isfinite(a)
    report("K3", f"sc3_row (stage-9 point_row recipe on files without header lookups) vs TD4/TD8 ({n} numbers at 7 tau points); letters/onsets of the beta drive in H5 use the same rules",
           "rel. diff <= 1e-10 after rounding to the 10 printed digits of TD4/TD8", f"max relative difference {worst:.1e}", worst <= 1e-10, kind="exact")



def test_K4():
    figs = ["TS1_shock_speed_vs_tau_N200", "TS2_kinematic_waves_N200", "TS3_entry_vs_exit_drive_N200", "TS4_bridge_traffic_lights_N100",
            "TS5_translation_pulsed_initiation_N200", "TS6_flux_loops_N200", "VS1_cround_validation_N6", "VS2_shock_locator_check_N200"]
    summ = open(os.path.join(DATA, "fig_summary_cround.txt"), encoding="utf-8").read()
    missing_png = [f for f in figs if not os.path.exists(os.path.join(HERE, "figures", f + ".png"))]
    missing_cap = [f for f in figs if f + ".png: " not in summ]
    tx = os.path.join(HERE, "..", "-- Plain Codes", "txt")
    pairs = [("tasep2.c", os.path.join(HERE, "..", "-- Plain Codes", "tasep2.c"), "tasep2_c.txt"), ("cround.py", os.path.join(HERE, "cround.py"), "cround_py.txt"),
             ("test_cround.py", os.path.join(HERE, "test_cround.py"), "test_cround_py.txt"), ("fig_cround.py", os.path.join(HERE, "fig_cround.py"), "fig_cround_py.txt")]
    bad = [n for n, src, t in pairs if not os.path.exists(os.path.join(tx, t)) or open(src, "rb").read() != open(os.path.join(tx, t), "rb").read()]
    prods = ["TS1_shock_speed.csv", "TS2_kinematic_waves.csv", "TS3_entry_drive.csv", "TS4_bridge.csv", "TS5_translation.csv", "TS6_flux_N200.csv"]
    miss_prod = [f for f in prods if not os.path.exists(os.path.join(DATA, f))]
    report("K4", "8 PNGs and their data captions, 4 txt copies byte-identical, 6 product CSVs, run times logged (largest family run time in the table below < 1 h)",
           "present / identical", f"missing PNG {missing_png or 'none'}; missing captions {missing_cap or 'none'}; txt differences {bad or 'none'}; missing CSVs {miss_prod or 'none'}",
           not (missing_png or missing_cap or bad or miss_prod), kind="exact")


# --------------------------------------------------------------------------- main

TESTS = {"G1": test_G1, "G2": test_G2, "G3": test_G3, "G4": test_G4, "G6": test_G6, "G7": test_G7_G8,
         "G8": None, "G9": test_G9, "G9n": test_G9n, "G10": test_G10, "G11": test_G11, "G12": test_G12, "G13": test_G13,
         "G14": test_G14, "K1": test_K1, "K2": test_K2, "S": test_S,
         "H1": test_H1, "H2": test_H2, "H3": test_H3, "H4": test_H4, "H5": test_H5, "H6": test_H6, "H7": test_H7, "H8": test_H8, "K3": test_K3, "K4": test_K4}
ORDER = ["G1", "G2", "G3", "G4", "G6", "G7", "G9", "G9n", "G10", "G11", "G12", "G13", "G14", "K1", "K2", "K3", "H1", "H2", "H3", "H4", "H5", "H6", "H7", "H8", "K4"]


def main(argv):
    names = [a for a in argv if not a.startswith("--")] or ORDER
    os.makedirs(DATA, exist_ok=True)
    t0 = time.perf_counter()
    if any(n in names for n in ("G13", "G14", "G9", "G10", "G11", "G12", "K2")):
        ensure_sc0()
    for n in names:
        t1 = time.perf_counter()
        if n == "G8":
            continue
        TESTS[n]()
        TIMES[n] = time.perf_counter() - t1
    wall = time.perf_counter() - t0
    lines = ["| test | expected | measured +/- error | pass/fail |", "|---|---|---|---|"]
    lines += [f"| {n} {t} | {e} | {m} | {p} |" for n, t, e, m, p in RESULTS]
    cnt = {}
    for r in RESULTS:
        cnt[r[4]] = cnt.get(r[4], 0) + 1
    lines += ["", ", ".join(f"{v} {k}" for k, v in cnt.items()) + f"; wall time {wall:.0f} s",
              "times per test (s): " + ", ".join(f"{k} {v:.0f}" for k, v in TIMES.items())]
    text = "\n".join(lines)
    with open(os.path.join(DATA, "test_report_cround.md"), "w") as f:
        f.write(text + "\n")
    return 0 if set(cnt) <= {"pass", "reported"} else 1


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
