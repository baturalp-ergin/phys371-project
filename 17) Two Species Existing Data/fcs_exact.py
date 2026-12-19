"""fcs_exact.py - stage 17: exact small-N counting statistics of the species-1 exit current
(EXISTING_2SPECIES.md A.4). Tilted generator: the rates of rule (c) (species 1 leaves at site N)
carry the factor e^s; the scaled cumulant generating function lambda(s) is its largest eigenvalue
(static) or ln(mu_max)/tau of the tilted one-period map (square-wave drive).
J1 = lambda'(0), variance rate = lambda''(0), Fano factor F1 = lambda''(0) / lambda'(0).

Reuses `5) Two-Species TASEP Exact/tasep2_exact.py` (moves_fast, article_rates, steady_state) read-only.

  py -3.12 fcs_exact.py      print F1 for the EX1 cases (N = 6)
"""

import os
for _v in ("OMP_NUM_THREADS", "MKL_NUM_THREADS", "OPENBLAS_NUM_THREADS"):
    os.environ[_v] = "1"

import importlib.util
import sys

import numpy as np
from scipy.linalg import expm

HERE = os.path.dirname(os.path.abspath(__file__))
STAGE5 = os.path.join(HERE, "..", "5) Two-Species TASEP Exact")
B0 = 0.275


def tasep2_exact():
    if "tasep2_exact" not in sys.modules:
        spec = importlib.util.spec_from_file_location("tasep2_exact", os.path.join(STAGE5, "tasep2_exact.py"))
        mod = importlib.util.module_from_spec(spec)
        sys.modules["tasep2_exact"] = mod
        spec.loader.exec_module(mod)
    return sys.modules["tasep2_exact"]


def split_generator(N, b1, b2):
    """Dense (L0, A): L0 = generator without the rule-(c) jumps (diagonal keeps all escape rates),
    A = the rule-(c) jump matrix (species-1 exits). The tilted generator is L0 + e^s A."""
    X = tasep2_exact()
    r = X.article_rates(b1, b2)
    n = 3 ** N
    L0, A = np.zeros((n, n)), np.zeros((n, n))
    for k, (src, tgt, rate) in enumerate(X.moves_fast(N, r)):
        if rate == 0.0 or src.size == 0:
            continue
        L0[src, src] -= rate                       # escape rate (diagonal), every rule
        M = A if k == 2 else L0                    # k = 2: rule (c), 1 -> 0 at site N   [Part 0]
        np.add.at(M, (tgt, src), rate)
    return L0, A


def scgf_static(L0, A, s):
    """lambda(s) = largest real eigenvalue of L0 + e^s A."""
    return float(np.max(np.linalg.eigvals(L0 + np.exp(s) * A).real))


def scgf_drive(G1, G2, tau, s):
    """lambda(s) = ln mu_max / tau of M(s) = exp(L2(s) tau/2) exp(L1(s) tau/2) (first half: s = +1,
    beta1 = beta0 - dbeta)."""
    M = expm((G2[0] + np.exp(s) * G2[1]) * tau / 2) @ expm((G1[0] + np.exp(s) * G1[1]) * tau / 2)
    mu = np.max(np.abs(np.linalg.eigvals(M)))
    return float(np.log(mu) / tau)


def derivatives(f, h):
    """lambda'(0), lambda''(0) by 5-point central differences (error O(h^4))."""
    fp = (8 * (f(h) - f(-h)) - (f(2 * h) - f(-2 * h))) / (12 * h)
    fpp = (-f(2 * h) + 16 * f(h) - 30 * f(0.0) + 16 * f(-h) - f(-2 * h)) / (12 * h * h)
    return fp, fpp


def perturbative_static(L0, A):
    """Exact lambda', lambda'' from the steady state p and the fundamental matrix:
    lambda' = 1.A p;  lambda'' = 1.A p + 2 1.A x,  L x = -(A p - lambda' p), 1.x = 0,  L = L0 + A."""
    L = L0 + A
    n = L.shape[0]
    w, v = np.linalg.eig(L)
    p = np.real(v[:, np.argmax(w.real)])
    p /= p.sum()
    one = np.ones(n)
    l1 = one @ A @ p
    rhs = -(A @ p - l1 * p)
    M = np.vstack([L, one])                          # least squares with the constraint row
    x = np.linalg.lstsq(M, np.concatenate([rhs, [0.0]]), rcond=None)[0]
    l2 = l1 + 2 * one @ A @ x
    return float(l1), float(l2), p


def fano_static(N, b1=B0, b2=B0, h=1e-2):
    L0, A = split_generator(N, b1, b2)
    return derivatives(lambda s: scgf_static(L0, A, s), h)


def fano_drive(N, dbeta, tau, h=1e-2):
    G1 = split_generator(N, B0 - dbeta, B0 + dbeta)
    G2 = split_generator(N, B0 + dbeta, B0 - dbeta)
    return derivatives(lambda s: scgf_drive(G1, G2, tau, s), h)


CASES = (("static", None), ("tau30", 30.0), ("tau120", 120.0))


def exact_cases(N=6, h=1e-2):
    """{case: (J1, var rate, F1)} for the EX1 cases."""
    out = {}
    for name, tau in CASES:
        l1, l2 = fano_static(N, h=h) if tau is None else fano_drive(N, 0.1, tau, h=h)
        out[name] = (l1, l2, l2 / l1)
    return out


if __name__ == "__main__":
    for k, (l1, l2, F) in exact_cases().items():
        print(f"{k}: J1 = {l1:.10f}, var rate = {l2:.10f}, F1 = {F:.6f}")
