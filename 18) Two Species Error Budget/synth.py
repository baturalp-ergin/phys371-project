"""synth.py - stage 18: synthetic data with known answers for the estimator tests (spec B.4, tests V5-V10).
Analysed by exactly the production code (errbudget.py toolkit, stage-15 sdamp estimators, stage-9 rise_onset).
"""
import os
for _v in ("OMP_NUM_THREADS", "MKL_NUM_THREADS", "OPENBLAS_NUM_THREADS"):
    os.environ[_v] = "1"
import math
import numpy as np
from scipy.signal import lfilter


def ar1(tau, n, rng):
    """AR(1) series with integrated autocorrelation time tau: phi = (2 tau - 1)/(2 tau + 1); unit innovations."""
    phi = (2 * tau - 1) / (2 * tau + 1)
    x = lfilter([1.0], [1.0, -phi], rng.standard_normal(n))
    return x, phi, 1 / (1 - phi ** 2)          # series, phi, stationary variance


def ar1_with_transient(tau, n, Tr, amp, rng):
    """AR(1) plus amp * sigma_x * exp(-t/Tr) (known transient of length Tr samples)."""
    x, phi, var = ar1(tau, n, rng)
    return x + amp * math.sqrt(var) * np.exp(-np.arange(n) / Tr)


def shock_halves(N, v_inf, ell, D, sig_loc, h, dt, S, M, rng):
    """Synthetic x-hat arrays (S, M, 2h) as the stage-15 collect returns: in every half-period the wall
    starts at x = 10, moves with v(x) = v_inf (1 - e^{-x/ell})(1 - e^{-(N-x)/ell}) plus diffusion D and is
    seen with locator noise sig_loc; nan outside 10 <= x <= N - 10 (locator acceptance)."""
    X = np.full((S, M, 2 * h), np.nan)
    for s in range(S):
        for m in range(M):
            for half in (0, 1):
                x = 10.0 + 1e-6
                for j in range(h):
                    v = v_inf * (1 - math.exp(-x / ell)) * (1 - math.exp(-(N - x) / ell))
                    x = min(max(x + v * dt + math.sqrt(2 * D * dt) * rng.standard_normal(), 1.0), N - 5.0)
                    xo = x + sig_loc * rng.standard_normal()
                    if 10 <= xo <= N - 10:
                        X[s, m, half * h + j] = xo
    RL, RR = np.full(X.shape, 0.3), np.full(X.shape, 0.7)
    return X, RL, RR


def sigmoid_curve(x, x0, w, As=0.06):
    return As / (1 + np.exp(-(x - x0) / w))
