"""exact_lk.py - exact master equation of the two-species TASEP (bridge model) with Langmuir
kinetics and swap rate delta, for N <= 6 (3^N states). Stage 22 (APPENDIX_2SPECIES.md B, tests
Z3-Z5, Z17). Version 1.0.

Generator L = L_bridge + L_LK:
  L_bridge : rules (a)-(g), built by 5) .../tasep2_exact.build_generator (read-only reuse);
  L_LK     : (h) 0 -> 1 and 0 -> 2 at every site, rate omegaA each; (i) 1 -> 0, 2 -> 0, rate omegaD.
Static state: null vector of L (dense LU, normalised). Drive: square wave, Floquet map
M = E2^50 E1^50 with E_k = expm(L_k tau/100), periodic state P(t_0) = eigenvector of M with
eigenvalue 1, then P(t_i) at t_i = i tau/100 (as tasep2_exact.floquet).
"""
import importlib.util
import os
import sys

import numpy as np
import scipy.linalg as sla
import scipy.sparse as sp

sys.dont_write_bytecode = True
HERE = os.path.dirname(os.path.abspath(__file__))
EXACT_PATH = os.path.join(HERE, "..", "5) Two-Species TASEP Exact", "tasep2_exact.py")


def exact2():
    """tasep2_exact.py of stage 5, imported by path (never copied)."""
    if "tasep2_exact" in sys.modules:
        return sys.modules["tasep2_exact"]
    spec = importlib.util.spec_from_file_location("tasep2_exact", EXACT_PATH)
    mod = importlib.util.module_from_spec(spec)
    sys.modules["tasep2_exact"] = mod
    spec.loader.exec_module(mod)
    return mod


def rates(beta1, beta2, alpha=1.0, delta=1.0, gamma=1.0):
    """Rates(alpha1, alpha2, beta1, beta2, delta, gamma1, gamma2) of stage 5."""
    return exact2().Rates(alpha, alpha, beta1, beta2, delta, gamma, gamma)


def lk_generator(N, omegaA, omegaD):
    """Langmuir part: attachment (h) and detachment (i) at every site (columns sum to zero)."""
    tau = exact2().site_values(N)
    c = np.arange(3 ** N)
    rows, cols, vals = [], [], []
    esc = np.zeros(3 ** N)
    for i in range(N):
        p = 3 ** i
        for src_val, tgt_val, rate in ((0, 1, omegaA), (0, 2, omegaA), (1, 0, omegaD), (2, 0, omegaD)):
            if rate == 0.0:
                continue
            m = tau[:, i] == src_val
            src = c[m]
            rows.append(src + (tgt_val - src_val) * p); cols.append(src); vals.append(np.full(src.size, rate))
            esc[src] += rate
    rows.append(c); cols.append(c); vals.append(-esc)
    return sp.csc_matrix((np.concatenate(vals), (np.concatenate(rows), np.concatenate(cols))),
                         shape=(3 ** N, 3 ** N))


def generator(N, r, omegaA=0.0, omegaD=0.0):
    L = exact2().build_generator(N, r)
    if omegaA or omegaD:
        L = L + lk_generator(N, omegaA, omegaD)
    return L.tocsc()


def steady(L):
    """Null vector of L: replace one row by the normalisation, dense solve (N <= 6)."""
    A = L.toarray()
    A[-1, :] = 1.0
    b = np.zeros(A.shape[0]); b[-1] = 1.0
    return np.linalg.solve(A, b)


def static(N, beta, omegaA=0.0, omegaD=0.0, alpha=1.0, delta=1.0, gamma=1.0):
    """Static observables (tasep2_exact.observables) of the model with Langmuir kinetics."""
    r = rates(beta, beta, alpha, delta, gamma)
    P = steady(generator(N, r, omegaA, omegaD))
    obs = exact2().observables(P, N, r)
    obs["P"] = P
    return obs


def floquet(N, beta0, dbeta, tau, omegaA=0.0, omegaD=0.0, n_phase=100, delta=1.0):
    """Periodic state of the square-wave drive; <n_k>(t_i), Delta_k^2(t_i), spread."""
    L1 = generator(N, rates(beta0 - dbeta, beta0 + dbeta, delta=delta), omegaA, omegaD).toarray()
    L2 = generator(N, rates(beta0 + dbeta, beta0 - dbeta, delta=delta), omegaA, omegaD).toarray()
    E1, E2 = sla.expm(L1 * tau / n_phase), sla.expm(L2 * tau / n_phase)
    half = n_phase // 2
    M = np.linalg.matrix_power(E2, half) @ np.linalg.matrix_power(E1, half)
    w, V = np.linalg.eig(M)
    k = int(np.argmin(np.abs(w - 1.0)))
    assert abs(w[k] - 1.0) < 1e-9, "leading Floquet multiplier is not 1"
    P = V[:, k].real / V[:, k].real.sum()
    P_t = []
    for i in range(n_phase):
        P_t.append(P)
        P = (E1 if i < half else E2) @ P
    P_t = np.array(P_t)
    tv = exact2().site_values(N)
    n1, n2 = (tv == 1).sum(1), (tv == 2).sum(1)
    m1, m2 = P_t @ n1, P_t @ n2
    v1, v2 = P_t @ n1 ** 2 - m1 ** 2, P_t @ n2 ** 2 - m2 ** 2
    return {"n1": m1, "n2": m2, "var1": v1, "var2": v2, "P_t": P_t,
            "spread": np.sqrt(np.sum(v1 + v2) / n_phase)}


if __name__ == "__main__":
    o = static(4, 0.275, 0.125, 0.25)
    print("N=4 Omega=1 static: J1 =", o["J1"], " n1 =", o["n1"])
