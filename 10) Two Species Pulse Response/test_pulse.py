"""test_pulse.py - tests P1-P18 of stage 10 (PULSE_2SPECIES.md Part D).

  python test_pulse.py --stop1       P1-P10 (Part F step 2)
  python test_pulse.py P2 P6         only these tests
  python test_pulse.py --batch-check verify the finished PR1-PR3 batch (markers in %TEMP%)

Never starts tasep2 (the runs are made by pulse.py on the PC). Results are merged into
data/test_report_pulse.md. Run with the python.org install (py -3.12). The functions between
"BEGIN COPY" and "END COPY" are verbatim copies of stage-8 and stage-9 code (Part 0; test P1).

Errors: tasep2 keeps, per strobe cell, the sums over blocks of the count and of its square, so
every cell has a block error but block vectors of whole histograms are not available at
N = 100. Tests on histograms therefore use chi^2 over n1 with the cell errors (cells treated as
independent; the pilot showed block and multinomial errors of P(n1, t) agree), not T^2.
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
from scipy.stats import t as t_dist

import pulse as L

REPORT = os.path.join(L.DATA, "test_report_pulse.md")
REPORT_TITLE = "Test report, stage 10 (two species, pulse response)"
ROW_PREFIX = "| P"
P_LO, P_HI = 0.00135, 0.99865
RESULTS = []
ACCEPTED = {}
FRESH = False
REF = os.path.join(L.HERE, "Ref Figures")
READINGS = f"""\
Python: {sys.executable} {sys.version.split()[0]}; NumPy {np.__version__}, SciPy \
{__import__('scipy').__version__} (python.org install on the PC, user decision 2026-11-29).

## Readings of the published figures (PULSE_2SPECIES.md Part A; recorded before any comparison)

- Figs. 10-11: every published curve sums to n1 - 1 (rho30 curves to 29.00, rho65 to 64.00), as
  [YY] Fig. 2 in stage 8; the published site axis is zero-based (published i + 1 = our i).
- Fig. 9: P(n1, t) is normalised to 1 on the leg n2 < n1; its n1 axis is not offset.
- Fig. 12: the first x tick label reads "100" but its tick is at t = 200 (ticks every 200 from 200
  to 1400). Peak times: n1 > 50 at t ~ 260 (0.00251), n1 < 50 at t ~ 360 (0.00154), all n1 at
  t ~ 300 (0.00388).
- Pulse length: [YY] state 100 of tau = 10 000 (= 0.01 tau); the thesis ([YT] Sec. 4.2.3) says
  both "one tenth of a period" and "t = 0.01 tau". [YY]'s value is used (test P17).
"""


# =============================================================================
# Copied verbatim from stages 8 and 9 (Part 0; test P1)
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


# BEGIN COPY from "8) Two Species Large N/test_largeN.py" v(none; git 3590a98 + stage-neutral refactor 2026-11-30), function REQUIRED_HEADER; do not edit here
REQUIRED_HEADER = ["N", "alpha1", "alpha2", "beta1", "beta2", "delta", "gamma1", "gamma2",
                   "t_warm", "T", "seed", "init", "program", "compile_flags", "driver", "build"]
# END COPY


# BEGIN COPY from "8) Two Species Large N/test_largeN.py" v(none; git 3590a98 + stage-neutral refactor 2026-11-30), function BAD_NAME; do not edit here
BAD_NAME = re.compile(r"(_v\d|_new|_old|copy|\(1\)|final)", re.I)
# END COPY


# BEGIN COPY from "9) Two Species Large N Driven/test_driven.py" v(none; stage 9, 2026-11-30), function source_block; do not edit here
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
# END COPY


# =============================================================================
# Data access and pooling (new code)
# =============================================================================

_OUT = {}


def out_of(path):
    if path not in _OUT:
        _OUT[path] = L.read_output(path)
    return _OUT[path]


_SP, _SC = {}, {}


def sp(o):
    """Cached strobe_p of a run (the files are large)."""
    if o["path"] not in _SP:
        _SP[o["path"]] = L.strobe_p(o)
    return _SP[o["path"]]


def sc(o):
    if o["path"] not in _SC:
        _SC[o["path"]] = L.strobe_cond(o)
    return _SC[o["path"]]


def family_outs(fam):
    return [out_of(r.path) for r in L.FAMILIES[fam]()]


def leg_curve(o, t):
    """Leg-normalised P(n1, t) and its error at strobe time t of one run, and the samples."""
    S = sp(o)
    j = next(j for j, v in S.items() if abs(v[0] - t) < 1e-9)
    _, P, E, C = S[j]
    return L.leg_P(P), L.leg_P_err(P, np.nan_to_num(E), int(L.hval(o, "periods"))), C


def pooled_leg(outs, t):
    """Mean over seeds (equal periods) of leg P(n1, t); error sqrt(sum e^2) / S."""
    cs = [leg_curve(o, t) for o in outs]
    m = np.mean([c[0] for c in cs], axis=0)
    e = np.sqrt(np.sum([c[1] ** 2 for c in cs], axis=0)) / len(cs)
    return m, e


def static_leg(paths):
    """Leg P(n1) of the time-weighted p(n1, n2) of static runs, pooled over seeds (equal T)."""
    Ps, Es = zip(*[L.p_matrix(out_of(p)) for p in paths])
    P, E = np.mean(Ps, axis=0), np.sqrt(np.sum(np.square(Es), axis=0)) / len(Ps)
    return L.leg_P(P), L.leg_P_err(P, E, 0)


def static_paths(fam):
    return L.r2_stage8() if fam == "PR1" else [r.path for r in L.pr3_runs()]


def cond_at(outs, t, n1):
    """rho_{n1}(i, t) pooled over seeds, weighted by the samples with that n1 on the leg."""
    rows, ws = [], []
    for o in outs:
        S = sp(o)
        j = next(j for j, v in S.items() if abs(v[0] - t) < 1e-9)
        cond = sc(o)
        if (j, n1) in cond:
            rows.append(cond[(j, n1)][0])
            ws.append(S[j][3][n1, :n1].sum())
    if not rows:
        return None
    return np.average(np.array(rows), axis=0, weights=ws)


def delta1_with_err(m_t, e_t, m_inf, e_inf, split=50):
    """delta1 raw, noise floor and error (delta method) for (below, above, all)."""
    d = m_t - m_inf
    v = e_t ** 2 + e_inf ** 2
    n = np.arange(len(d))
    out = []
    for sel in (n < split, n > split, np.ones_like(n, bool)):
        raw, floor = float((d[sel] ** 2).sum()), float(v[sel].sum())
        err = math.sqrt(float((4 * d[sel] ** 2 * v[sel] + 2 * v[sel] ** 2).sum()))
        out.append((raw, floor, err))
    return out


def read_ref(name):
    """Digitised [YY] figure: {curve label: array of rows (x, y)}."""
    res = {}
    with open(os.path.join(REF, name)) as f:
        for s in f:
            if s.startswith("#") or s[0].isalpha() and s.split(",")[0] in ("t", "part"):
                continue
            k, x, y = s.strip().split(",")
            res.setdefault(k, []).append((float(x), float(y)))
    return {k: np.array(v) for k, v in res.items()}


def rms_P(m, ref):
    """rms of our P(n1) (linear interpolation in n1) against the digitised points."""
    ours = np.interp(ref[:, 0], np.arange(len(m)), m)
    return float(np.sqrt(np.mean((ours - ref[:, 1]) ** 2)))


def rms_rho(rho, ref):
    """rms of our rho(i), i = 1..N, against digitised points at published i (+1 = our i)."""
    ours = np.interp(ref[:, 0] + 1, np.arange(1, len(rho) + 1), rho)
    return float(np.sqrt(np.mean((ours - ref[:, 1]) ** 2)))


# =============================================================================
# P1 copied blocks
# =============================================================================

COPY_RE_10 = re.compile(r'^# BEGIN COPY from "([89]\) [^/"]+)/([^"]+)" v.*, function (\S+); do not edit here$')


def blocks_of(path):
    with open(path, encoding="utf-8") as f:
        lines = f.read().split("\n")
    out, k = [], 0
    while k < len(lines):
        m = COPY_RE_10.match(lines[k])
        if m:
            j = lines.index("# END COPY", k)
            out.append((m.group(1), m.group(2), m.group(3), "\n".join(lines[k + 1:j]) + "\n"))
            k = j
        k += 1
    return out


def test_P1():
    root = os.path.join(L.HERE, "..")
    for f in [x for x in ("pulse.py", "test_pulse.py", "fig_pulse.py")
              if os.path.exists(os.path.join(L.HERE, x))]:
        b = blocks_of(os.path.join(L.HERE, f))
        bad = [n for d, src, n, text in b if source_block(os.path.join(root, d, src), n) != text]
        report("P1", f"{f}: every BEGIN COPY ... END COPY block = its source in folder 8 or 9",
               "byte-identical", f"{len(b) - len(bad)} of {len(b)} identical"
               + (f"; differing: {', '.join(bad)}" if bad else ""), bool(b) and not bad)


# =============================================================================
# P2-P10 (STOP 1)
# =============================================================================

PAIRS = {"Fig. 10": ("YY_fig10_digitized.csv", 30), "Fig. 11": ("YY_fig11_digitized.csv", 65)}


def test_P2():
    """Base rate (Correction 2026-11-30, user): Fig. 9 decides by rms; the profiles of Figs.
    10-11 are tested by chi^2 of ours - theirs against the combined noise (our per-site sigma
    and theirs from the roughness of their curve), both pairings, both bases."""
    f9 = read_ref("YY_fig9_digitized.csv")["t=10000"]
    r9 = {}
    for fam in ("PR1", "PR2"):
        B = L.BASES[fam]
        outs = family_outs(fam)
        m, e = pooled_leg(outs, 0.0)
        r9[B] = rms_P(m, f9)
        report("P2", f"B = {B:g}: Fig. 9 P(n1, t = 10 000) (our strobe t = 0) vs [YY]", "rms (report)",
               f"rms {r9[B]:.5f}", "report")
    chosen = min(r9, key=r9.get)
    report("P2", "base rate: smaller Fig. 9 rms (user decision 2026-11-30)", "rms <= 0.001",
           f"chosen B = {chosen:g} (rms {r9[chosen]:.5f} vs {max(r9.values()):.5f})",
           r9[chosen] <= 0.001)
    for fam in ("PR1", "PR2"):
        B = L.BASES[fam]
        outs = family_outs(fam)
        for fig, (csv, lab) in PAIRS.items():
            ref = read_ref(csv)["t=10000"]
            s_th = roughness(ref[:, 1])
            for pair, n1 in (("n1 - 1", lab - 1), ("n1", lab)):
                rho, err = cond_at_err(outs, 0.0, n1)
                ours = np.interp(ref[:, 0] + 1, np.arange(1, len(rho) + 1), rho)
                oerr = np.interp(ref[:, 0] + 1, np.arange(1, len(rho) + 1), err)
                z = (ours - ref[:, 1]) / np.sqrt(oerr ** 2 + s_th ** 2)
                ok, txt = chi2_verdict(z, 0, 4.0)
                rms = float(np.sqrt(np.mean((ours - ref[:, 1]) ** 2)))
                report("P2", f"B = {B:g}: {fig} rho_{lab} at t = 10 000, label read as {pair} (our "
                       f"rho_{n1})", "chi^2 vs combined noise in 99.73 % (chosen base, better pairing)",
                       f"rms {rms:.4f}; our sigma rms {np.sqrt(np.mean(oerr ** 2)):.4f}, theirs "
                       f"{s_th:.4f}; {txt}", ok if (B == chosen and pair == "n1 - 1") else "report")
    return chosen


def roughness(y):
    """Noise of a digitised curve from its roughness: rms of second differences / sqrt(6)
    (white noise of sigma gives second differences of variance 6 sigma^2)."""
    return float(np.sqrt(np.mean(np.diff(y, 2) ** 2)) / math.sqrt(6))


def cond_at_err(outs, t, n1):
    """rho_{n1}(i, t) and its error pooled over seeds, weights = samples with that n1 on the leg."""
    rows, errs, ws = [], [], []
    for o in outs:
        S = sp(o)
        j = next(j for j, v in S.items() if abs(v[0] - t) < 1e-9)
        cond = sc(o)
        if (j, n1) in cond:
            rows.append(cond[(j, n1)][0])
            errs.append(cond[(j, n1)][1])
            ws.append(S[j][3][n1, :n1].sum())
    w = np.array(ws, float)[:, None]
    return (w * np.array(rows)).sum(0) / w.sum(), np.sqrt((w ** 2 * np.array(errs) ** 2).sum(0)) / w.sum()


def test_P3_P4_P5():
    d3 = d4 = 0.0
    frac = []
    for fam in ("PR1", "PR2"):
        for o in family_outs(fam):
            for (j, n1), (rho, err) in sc(o).items():
                d3 = max(d3, abs(np.nansum(rho) - n1) / n1)
            for j, (t, P, E, C) in sp(o).items():
                d4 = max(d4, abs(L.leg_P(P).sum() - 1.0))
            sched = o["header"]["schedule (d:beta1:beta2)"]
            pieces = [tuple(float(x) for x in p.split(":")) for p in sched.split(",")]
            tau = L.hval(o, "tau")
            frac.append(sum(d for d, b1, b2 in pieces if b1 == L.PULSE_BETA1) / tau)
    report("P3", "sum rule sum_i rho_{n1}(i, t) = n1, all PR1/PR2 strobe times", "relative <= 1e-12",
           f"max {d3:.1e}", d3 <= 1e-12)
    report("P4", "leg normalisation sum_{n1} P(n1, t) = 1, all strobe times", "round-off",
           f"max abs deviation {d4:.1e}", d4 <= 1e-12)
    dev = max(abs(f - 0.01) for f in frac)
    report("P5", "fraction of the period with beta1 = 0.535 (run headers)", "100 / 10 000 to 1e-9",
           f"{min(frac):.12g} .. {max(frac):.12g}", dev <= 1e-9)


def test_P6():
    """Correction 2026-11-30 (user): static errors from the seed scatter (the block errors of the
    static runs are about 2x too small: blocks shorter than the flip time); a failure is a
    'report' (not relaxed within tau = 1e4), with the leg weights."""
    for fam in ("PR1", "PR2"):
        outs = family_outs(fam)
        m, e = pooled_leg(outs, 0.0)
        legs = [L.leg_P(L.p_matrix(out_of(p))[0]) for p in static_paths(fam)]
        ms, es = np.mean(legs, 0), np.std(legs, 0, ddof=1) / math.sqrt(len(legs))
        sel = (m > 1e-4) | (ms > 1e-4)
        z = ((m - ms) / np.sqrt(e ** 2 + es ** 2))[sel]
        ok, txt = chi2_verdict(z, 1, zmax_t(len(legs) - 1))
        w_end = [L.leg_weight(sp(o)[0][1]) for o in outs]
        w_st = [L.leg_weight(L.p_matrix(out_of(p))[0]) for p in static_paths(fam)]
        report("P6", f"B = {L.BASES[fam]:g}: P(n1, inf) from the strobe at t = 0 vs the static run "
               f"({'stage-8 R2' if fam == 'PR1' else 'PR3'}), chi^2 over n1, static errors = seed scatter",
               "chi^2 in 99.73 %; else report: not relaxed within tau = 1e4",
               f"{txt}; leg weight end of period {np.mean(w_end):.3f}, static {np.mean(w_st):.3f} "
               f"+- {np.std(w_st, ddof=1) / math.sqrt(len(w_st)):.3f}", True if ok else "report")


def delta_table(fam):
    outs = family_outs(fam)
    mi, ei = pooled_leg(outs, 0.0)
    return {t: delta1_with_err(*pooled_leg(outs, t), mi, ei) for t in L.STROBE if t > 0}


def test_P7():
    for fam in ("PR1", "PR2"):
        raw, floor, err = delta_table(fam)[1500.0][2]
        report("P7", f"B = {L.BASES[fam]:g}: delta1 noise floor at t = 1500 (all n1)",
               "floor <= 10 % of delta1", f"delta1 raw {raw:.3e}, floor {floor:.2e} "
               f"({floor / raw:.1%}), floor-subtracted {raw - floor:.3e} +- {err:.1e}",
               floor <= 0.1 * raw)


def test_P8():
    """Period doubling: P8 (2 seeds x 2 PR_PERIODS, B = 0.2675) against PR1 (2 seeds x PR_PERIODS):
    floor-subtracted delta1 at 5 times and P(n1, 300)."""
    A, Bo = family_outs("P8"), family_outs("PR1")
    ia, ea = pooled_leg(A, 0.0)
    ib, eb = pooled_leg(Bo, 0.0)
    for t in (120.0, 300.0, 600.0, 1000.0, 1500.0):
        ra, fa, sa = delta1_with_err(*pooled_leg(A, t), ia, ea)[2]
        rb, fb, sb = delta1_with_err(*pooled_leg(Bo, t), ib, eb)[2]
        z = ((ra - fa) - (rb - fb)) / math.hypot(sa, sb)
        report("P8", f"period doubling: floor-subtracted delta1(t = {t:g}), all n1, {2 * L.PR_PERIODS} vs "
               f"{L.PR_PERIODS} periods per seed", "change < 2 sigma",
               f"{ra - fa:.3e} vs {rb - fb:.3e} (z = {z:+.2f})", abs(z) < 2)
    ma, sa = pooled_leg(A, 300.0)
    mb, sb = pooled_leg(Bo, 300.0)
    sel = (ma > 1e-4) | (mb > 1e-4)
    z = ((ma - mb) / np.sqrt(sa ** 2 + sb ** 2))[sel]
    ok, txt = chi2_verdict(z, 1, zmax_t(19))
    report("P8", "period doubling: P(n1, 300)", "chi^2 in 99.73 % (no change)", txt, ok)


def test_P11_P12():
    outs = family_outs("PR1")
    f9 = read_ref("YY_fig9_digitized.csv")
    for t, lab in ((120.0, "120"), (300.0, "300"), (1500.0, "1500"), (0.0, "10000")):
        m, e = pooled_leg(outs, t)
        r = rms_P(m, f9[f"t={lab}"])
        report("P11", f"Fig. 9 P(n1, t = {lab}) vs [YY] (B = 0.2675)", "rms <= 0.001, else report",
               f"rms {r:.5f}", True if r <= 0.001 else "report")
    for fig, (csv, lab) in PAIRS.items():
        refs = read_ref(csv)
        for t, tl in ((120.0, "120"), (300.0, "300"), (1500.0, "1500"), (0.0, "10000")):
            ref = refs[f"t={tl}"]
            s_th = roughness(ref[:, 1])
            parts = []
            for pair, n1 in (("n1 - 1", lab - 1), ("n1", lab)):
                rho, err = cond_at_err(outs, t, n1)
                ours = np.interp(ref[:, 0] + 1, np.arange(1, len(rho) + 1), rho)
                oerr = np.interp(ref[:, 0] + 1, np.arange(1, len(rho) + 1), err)
                z = (ours - ref[:, 1]) / np.sqrt(oerr ** 2 + s_th ** 2)
                ok, txt = chi2_verdict(z, 0, 4.0)
                rms = float(np.sqrt(np.mean((ours - ref[:, 1]) ** 2)))
                parts.append((pair, rms, txt, ok))
            best = min(parts, key=lambda q: q[1])
            report("P12", f"{fig} rho_{lab}(i, t = {tl}), label read as n1 - 1 / as n1", "report both rms; "
                   "<= 0.015 for the better pairing (expected n1 - 1)",
                   "; ".join(f"{q[0]}: rms {q[1]:.4f}, {q[2]}" for q in parts) + f"; better: {best[0]}",
                   True if best[1] <= 0.015 else "report")


def delta_parts(fam="PR1", static=False):
    """Floor-subtracted delta1(t) (t = 20 ... 1500) for n1 < 50, n1 > 50, all, with errors."""
    outs = family_outs(fam)
    if static:
        legs = [L.leg_P(L.p_matrix(out_of(p))[0]) for p in static_paths(fam)]
        mi, ei = np.mean(legs, 0), np.std(legs, 0, ddof=1) / math.sqrt(len(legs))
    else:
        mi, ei = pooled_leg(outs, 0.0)
    ts = np.array([t for t in L.STROBE if t > 0])
    v = np.array([[(r - f, e) for r, f, e in delta1_with_err(*pooled_leg(outs, t), mi, ei)] for t in ts])
    return ts, v                      # v[t, part, (value, error)]


def test_P13_P16():
    ref = read_ref("YY_fig12_digitized.csv")
    yy = {"n1>50": (260, 0.00251), "n1<50": (360, 0.00154), "all": (300, 0.00388)}
    rms_var = {}
    for var, static in (("end of period", False), ("static run", True)):
        ts, v = delta_parts(static=static)
        rr = []
        for k, key in ((0, "n1<50"), (1, "n1>50"), (2, "inset all n1")):
            r = ref[key]
            o = np.interp(r[:, 0], ts, v[:, k, 0])
            rr.append(float(np.sqrt(np.mean((o - r[:, 1]) ** 2))))
        rms_var[var] = rr
        for k, nm in ((1, "n1>50"), (0, "n1<50"), (2, "all")):
            i = int(np.argmax(v[:, k, 0]))
            t_y, h_y = yy[nm]
            ok = abs(ts[i] - t_y) <= 40 and abs(v[i, k, 0] - h_y) <= 0.2 * h_y
            report("P13", f"Fig. 12 peak of delta1 ({nm}), P(n1, inf) from the {var}", "time +-40, height "
                   "+-20 % of [YY], else report", f"t = {ts[i]:g}, height {v[i, k, 0]:.2e} +- {v[i, k, 1]:.1e} "
                   f"([YY] {t_y}, {h_y}); rms against the digitised curve {rr[k]:.2e}", True if ok else "report")
    better = min(rms_var, key=lambda k: sum(rms_var[k]))
    report("P13", "which P(n1, inf) reproduces [YY] Fig. 12 (correction 2026-11-30)", "report",
           "; ".join(f"{k}: rms {', '.join(f'{x:.1e}' for x in v)} (n1<50, n1>50, all)"
                     for k, v in rms_var.items()) + f"; better: {better}", "report")
    # P14 (review 2026-11-30): on the static-run P(n1, inf) version (the one that reproduces
    # [YY] Fig. 12): first maximum near t = 140, dip near 230, main peak near 350; the dip depth
    # by a parametric bootstrap of delta1(n1 < 50) with its per-time errors (taken as independent,
    # conservative for differences of positively correlated neighbours).
    ts, v = delta_parts(static=True)
    y, e = v[:, 0, 0], v[:, 0, 1]
    w1, wd, w2 = (ts >= 80) & (ts <= 200), (ts > 160) & (ts <= 300), (ts >= 280) & (ts <= 460)

    def feats(yy):
        return np.max(yy[w1]), np.min(yy[wd]), np.max(yy[w2])
    m1, dip, m2 = feats(y)
    rng = np.random.default_rng(12345)
    bs = np.array([feats(y + e * rng.standard_normal(len(y))) for _ in range(4000)])
    d1, d2 = bs[:, 0] - bs[:, 1], bs[:, 2] - bs[:, 1]
    sig1 = float(np.std(d1))
    report("P14", "oscillation of delta1 (n1 < 50), P(n1, inf) from the static run: first maximum (t = 80-200), "
           "dip (160-300), main peak (280-460); dip depth by bootstrap", ">= 2 significant maxima reproduces "
           "[YY]'s oscillatory damping (report)",
           f"first maximum {m1:.2e} at t = {ts[w1][np.argmax(y[w1])]:g}, dip {dip:.2e} at t = "
           f"{ts[wd][np.argmin(y[wd])]:g}, main peak {m2:.2e} at t = {ts[w2][np.argmax(y[w2])]:g}; depth below the "
           f"first maximum {m1 - dip:.2e} +- {sig1:.1e} ({(m1 - dip) / sig1:.1f} sigma; positive in "
           f"{np.mean(d1 > 0):.1%} of 4000 samples, a fraction biased upward because max and min are taken "
           f"over noisy windows); below the main peak {m2 - dip:.2e} +- {np.std(d2):.1e}; "
           f"two-maximum structure {'significant' if (m1 - dip) / sig1 >= 3 else 'not significant'} at 3 sigma",
           "report")
    report("P15", "time scale of the oscillation against N/0.2 = 500", "report",
           f"spacing of the two maxima {ts[w2][np.argmax(y[w2])] - ts[w1][np.argmax(y[w1])]:g}", "report")
    ts, v = delta_parts(static=(better == "static run"))
    y, e = v[:, 1, 0], v[:, 1, 1]
    sel = (ts >= 400) & (y > 0)
    c, cov = np.polyfit(ts[sel], np.log(y[sel]), 1, w=y[sel] / e[sel], cov=True)
    res = (np.log(y[sel]) - np.polyval(c, ts[sel])) * y[sel] / e[sel]
    report("P16", f"recovery of delta1 (n1 > 50) for t >= 400: exponential fit (weighted, log), P(n1, inf) "
           f"from the {better}", "report rate and fit quality",
           f"rate {-c[0]:.2e} +- {math.sqrt(cov[0, 0]):.1e} per time unit (1/rate = {-1 / c[0]:.0f}); "
           f"chi^2 = {float(res @ res):.1f} for {int(sel.sum()) - 2} dof", "report")


def test_P17():
    report("P17", "thesis pulse length: [YT] Sec. 4.2.3 says one tenth of a period and t = 0.01 tau; "
           "[YY] Sec. IV says 100 of tau = 10 000", "recorded",
           "used [YY]: 100 = 0.01 tau (Part A, open point 2)", "report")


def test_P18():
    import glob as _g
    files = sorted(_g.glob(os.path.join(L.DATA, "P*_N100_*.csv")))
    base = ["N", "alpha1", "alpha2", "delta", "gamma1", "gamma2", "seed", "init", "program",
            "compile_flags", "driver", "build", "tasep2_c_sha256"]
    drive = ["schedule (d:beta1:beta2)", "strobe_times", "periods", "warm_periods"]
    static = ["beta1", "beta2", "t_warm", "T"]
    bad = []
    for p in files:
        h = out_of(p)["header"]
        need = base + (drive if "tau" in h else static)       # schedule runs / static runs (PR3)
        miss = [k for k in need if k not in h]
        if miss:
            bad.append((os.path.basename(p), miss))
    report("P18", "run-file headers (drive schedule, strobe times, driver, source hash, build)", "present",
           f"{len(files) - len(bad)} of {len(files)} complete" + (f"; first bad {bad[0]}" if bad else ""),
           bool(files) and not bad)
    cap = os.path.join(L.DATA, "fig_summary_pulse.txt")
    if os.path.exists(cap):
        before = open(cap).read()
        subprocess.run([sys.executable, os.path.join(L.HERE, "fig_pulse.py"), "--captions"], check=True)
        after = open(cap).read()
        report("P18", "captions regenerated by fig_pulse.py", "identical",
               "identical" if before == after else "DIFFERENT", before == after)
    figs = os.path.join(L.HERE, "figures")
    names = os.listdir(L.HERE) + os.listdir(L.DATA) + (os.listdir(figs) if os.path.isdir(figs) else [])
    bad_names = [f for f in names if BAD_NAME.search(f) or f.endswith((".c", ".exe", ".o"))]
    report("P18", "no duplicates: no C source, binary or .o, no _v2/_new/(1)/copy/final names", "none",
           f"{bad_names or 'none'}", not bad_names)


def test_P9_P10():
    for fam in ("PR1", "PR2"):
        outs = family_outs(fam)
        a, b = [leg_curve(o, 300.0)[:2] for o in outs]
        sel = (a[0] > 1e-4) | (b[0] > 1e-4)
        z = ((a[0] - b[0]) / np.sqrt(a[1] ** 2 + b[1] ** 2))[sel]
        ok, txt = chi2_verdict(z, 1, zmax_t(19))
        report("P9", f"B = {L.BASES[fam]:g}: seed scatter of P(n1, 300) against block errors "
               "(seed 1 vs seed 2)", "chi^2 in 99.73 %", txt, ok)
        report("P10", f"B = {L.BASES[fam]:g}: init independence, empty vs all1, P(n1, 300) "
               "(the same two runs as P9; chi^2 instead of T^2, see the docstring)",
               "chi^2 in 99.73 %", txt, ok)
        zs = []
        for t in (120.0, 300.0, 600.0, 1000.0, 1500.0):
            d = []
            for o in outs:
                mi, ei = leg_curve(o, 0.0)[:2]
                raw, floor, err = delta1_with_err(*leg_curve(o, t)[:2], mi, ei)[2]
                d.append((raw - floor, err))
            zs.append((d[0][0] - d[1][0]) / math.hypot(d[0][1], d[1][1]))
        ok, txt = chi2_verdict(zs, 0, zmax_t(19))
        report("P9", f"B = {L.BASES[fam]:g}: seed scatter of floor-subtracted delta1 at t = 120, 300, "
               "600, 1000, 1500 (delta-method errors)", "chi^2 in 99.73 %",
               f"{txt}; z = {', '.join(f'{x:+.2f}' for x in zs)}", ok)


# =============================================================================
# Batch verification (markers in %TEMP%\tasep2_batch_pulse)
# =============================================================================

BATCH_DIR = os.path.join(tempfile.gettempdir(), "tasep2_batch_pulse")


def test_batch(families):
    tag = "+".join(families)
    if not os.path.exists(os.path.join(BATCH_DIR, "batch_DONE.txt")):
        report("PB", f"batch {tag}", "batch_DONE.txt present", "not present", "not tested")
        return False
    if os.path.exists(os.path.join(BATCH_DIR, "batch_FAILED.txt")):
        with open(os.path.join(BATCH_DIR, "batch_FAILED.txt")) as f:
            report("PB", f"batch {tag}: batch_FAILED.txt", "absent", f.read().strip(), False)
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
    ok = not missing and not nonzero and all(r.name in log for r in runs)
    report("PB", f"batch {tag}: every planned run has a current output file and exit code 0",
           "all", f"{len(runs)} planned, {len(log)} logged, missing {missing or 'none'}, non-zero "
           f"{nonzero or 'none'}; run wall {min(walls):.0f}-{max(walls):.0f} s; {done}; {start}", ok)
    return ok


# =============================================================================
# Command line
# =============================================================================

TESTS = {"P11": test_P11_P12, "P13": test_P13_P16, "P17": test_P17, "P18": test_P18,
         "P1": test_P1, "P2": test_P2, "P3": test_P3_P4_P5, "P6": test_P6, "P7": test_P7,
         "P8": test_P8, "P9": test_P9_P10}
STOP1 = ["P1", "P2", "P3", "P6", "P7", "P8", "P9"]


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
    L.NO_RUN = True
    if "--batch-check" in argv:
        fams = [x for x in argv[argv.index("--batch-check") + 1:] if x in L.FAMILIES] or ["PR1", "PR2", "PR3"]
        ok = test_batch(fams)
        write_report()
        print("batch verified" if ok else "batch NOT verified")
        return 0 if ok else 1
    chosen = STOP1 if "--stop1" in argv else [a for a in argv if a in TESTS] or list(TESTS)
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
