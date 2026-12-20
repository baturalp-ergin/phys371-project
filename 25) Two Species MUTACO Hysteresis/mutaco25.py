"""mutaco25.py - stage 25: MUTACO [MU] applied to hysteresis-loop responses and to drive design.
Specification: HYST_MUTACO.md (problems P1-P3, tests, verdict rule). Run with ..\\.venv_mutaco\\Scripts\\python.exe.
MUTACO's search loop is used unchanged (B40, stage-23 policies); only simulators and responses are new.
Usage:  python mutaco25.py tests | p1 K | p2 K | p3 K | p3grid K | p2k1
        (K = target index; data/ gets one JSON per run; see HYST_MUTACO.md).
"""
import os
for _v in ("OMP_NUM_THREADS", "MKL_NUM_THREADS", "OPENBLAS_NUM_THREADS"):
    os.environ.setdefault(_v, "1")
import sys
import json
import math
import time
import importlib.util
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor

import numpy as np
import scipy.linalg as sla
import torch

sys.dont_write_bytecode = True
VERSION = "1.0"
HERE = Path(__file__).resolve().parent
CODE = HERE.parent
DATA = HERE / "data"
RAW = DATA / "raw"
DATA.mkdir(exist_ok=True)


def _load(name, rel):
    """Import another stage's module by relative path, read-only."""
    spec = importlib.util.spec_from_file_location(name, CODE / rel)
    m = importlib.util.module_from_spec(spec)
    sys.modules[name] = m
    spec.loader.exec_module(m)
    return m


m23 = _load("mutaco23_s23", "23) Two Species MUTACO/mutaco23.py")            # run_task, task_args helpers, B40 intent, bo/sobol
xn = _load("exactn_s14", "14) Two Species Exact Small N/exactn.py")           # half_map_dense, moments, response
ex = xn.ex                                                                     # stage 5 tasep2_exact (generator, lobe_areas)
pa = m23.pa                                                                    # stage 15 protA (KMC reader)
drv = pa.drv                                                                   # stage 9 driven (phase_summary)

ROOT = 2_500_000                       # MUTACO root seed and base of target seeds (spec: root 2 500 000 + target index)
N_PHASE = 100

# ---------------------------------------------------------------- exact loop ---------------
def exact_loop(N, delta, b0, db, tau, alpha=1.0):
    """Periodic state of the square drive at swap rate delta, via the half-period map [XN A.1]; <n1>, <n2>, variances at the
    100 phase points and the signed one-lobe areas (CLAUDE.md section 2)."""
    L1 = ex.build_generator(N, ex.article_rates(b0 - db, b0 + db, alpha, delta))
    _, P0, E_dt = xn.half_map_dense(N, L1, tau)                 # dense expm and eig, N <= 7
    rows = [P0]
    for _ in range(N_PHASE // 2 - 1):
        rows.append(E_dt @ rows[-1])
    m1, m2, v1, v2 = xn.moments(np.array(rows), N)
    n1, n2 = np.concatenate([m1, m2]), np.concatenate([m2, m1])   # second half by the CP symmetry
    A1, A2, _ = ex.lobe_areas(n1, n2)
    return {"n1": n1, "n2": n2, "var1": np.concatenate([v1, v2]), "var2": np.concatenate([v2, v1]), "A1": float(A1), "A2": float(A2)}


def area_curve(N, delta, b0, db, taus):
    """A1/N^2 at the given tau values."""
    return [exact_loop(N, delta, b0, db, t)["A1"] / N ** 2 for t in taus]


# ---------------------------------------------------------------- MUTACO plumbing ----------
def make_caps(names, lower, upper, identity, deterministic, meta, resp_names):
    from mutaco.types import ParameterAxis, ParameterSpec, ResponseAxis, ResponseSpec
    from mutaco.simulator import SimulatorCapabilities
    return SimulatorCapabilities(
        parameter_spec=ParameterSpec(tuple(ParameterAxis(n, lo, hi) for n, lo, hi in zip(names, lower, upper))),
        response_spec=ResponseSpec(tuple(ResponseAxis(n) for n in resp_names)),
        simulator_identity=identity, deterministic=deterministic, supports_context=True, definition_metadata=meta)


def result(values, extra):
    from mutaco.simulator import SimulationResult
    return SimulationResult(values, extra)


class ExactAreaSimulator:
    """P1: exact N-site bridge, theta = (delta, beta0), response = A1/N^2 at TAUS x DBETAS (noise free)."""
    NAMES = ("delta", "beta0")
    LOWER, UPPER = (0.6, 0.22), (2.0, 0.32)
    TAUS_N = (1, 2, 3, 4.5, 6, 8, 10, 14, 20, 30)
    HELD_N = (1.5, 2.5, 5, 7, 12, 25, 40)
    DBETAS = (0.05, 0.1)

    def __init__(self, N=5, noise=0.0):
        self.N = N
        self.noise = noise                       # relative synthetic noise of the observed response (0 = exact, spec P1)
        self.points = [(db, x) for db in self.DBETAS for x in self.TAUS_N]
        names = [f"A1_db{db:g}_tauN{x:g}" for db, x in self.points]
        self.names = names
        self._caps = make_caps(self.NAMES, self.LOWER, self.UPPER, "phys371-stage25-exact-area-N%d" % N, noise == 0.0,
                               {"N": N, "taus_over_N": list(self.TAUS_N), "dbetas": list(self.DBETAS), "driver": f"mutaco25.py {VERSION}"},
                               names)

    @property
    def capabilities(self):
        return self._caps

    def values(self, theta):
        d, b0 = float(theta[0]), float(theta[1])
        return [exact_loop(self.N, d, b0, db, x * self.N)["A1"] / self.N ** 2 for db, x in self.points]

    def held_out(self, theta):
        d, b0 = float(theta[0]), float(theta[1])
        return [exact_loop(self.N, d, b0, db, x * self.N)["A1"] / self.N ** 2 for db in self.DBETAS for x in self.HELD_N]

    def observe(self, theta, salt=0):
        """Observed response: exact values times (1 + noise * eps), eps ~ N(0,1) seeded by theta and salt (one draw per call)."""
        y = np.array(self.values(theta))
        if self.noise == 0.0:
            return y.tolist()
        rng = np.random.default_rng(abs(hash((round(float(theta[0]), 12), round(float(theta[1]), 12), salt))) % (2 ** 32))
        return (y * (1.0 + self.noise * rng.standard_normal(len(y)))).tolist()

    def evaluate(self, theta, context=None):
        th = [float(v) for v in theta.detach().cpu().tolist()]
        salt = int(context.evaluation_seed) if context is not None else 0
        y = self.observe(th, salt)
        return result(torch.tensor(y, dtype=theta.dtype, device=theta.device).contiguous(),
                      {"sem": [self.noise * abs(v) for v in self.values(th)]})


class ExactDesignSimulator:
    """P3: fixed model (delta = alpha = 1), theta = drive (tau/N, dbeta, beta0); response = 8 loop numbers (spec P3)."""
    NAMES = ("tau_over_N", "dbeta", "beta0")
    LOWER, UPPER = (3.0, 0.03, 0.22), (30.0, 0.12, 0.32)
    RESP = ("A1N2", "spreadN", "d1ampN", "d1phase", "q1", "q2", "q3", "q4")

    def __init__(self, N=5, noise=0.0):
        self.N = N
        self.noise = noise
        self._caps = make_caps(self.NAMES, self.LOWER, self.UPPER, "phys371-stage25-exact-design-N%d" % N, noise == 0.0,
                               {"N": N, "driver": f"mutaco25.py {VERSION}"}, self.RESP)
        self.names = list(self.RESP)

    @property
    def capabilities(self):
        return self._caps

    def values(self, theta):
        x, db, b0 = (float(v) for v in theta)
        F = exact_loop(self.N, 1.0, b0, db, x * self.N)
        N = self.N
        d = F["n1"] - F["n2"]
        amp, phi = xn.response(d)
        spread = math.sqrt(np.sum(F["var1"] + F["var2"]) / N_PHASE)
        q = [float(np.mean(d[25 * j:25 * (j + 1)])) / N for j in range(4)]
        return [F["A1"] / N ** 2, spread / N, amp / N, phi] + q

    def observe(self, theta, salt=0):
        """Observed response: exact values times (1 + noise * eps), eps seeded by theta and salt (as ExactAreaSimulator)."""
        y = np.array(self.values(theta))
        if self.noise == 0.0:
            return y.tolist()
        rng = np.random.default_rng(abs(hash((round(float(theta[0]), 12), round(float(theta[1]), 12), round(float(theta[2]), 12), salt))) % (2 ** 32))
        return (y * (1.0 + self.noise * rng.standard_normal(len(y)))).tolist()

    def evaluate(self, theta, context=None):
        th = [float(v) for v in theta.detach().cpu().tolist()]
        salt = int(context.evaluation_seed) if context is not None else 0
        return result(torch.tensor(self.observe(th, salt), dtype=theta.dtype, device=theta.device).contiguous(),
                      {"sem": [self.noise * abs(v) for v in self.values(th)]})


# ---- KMC area simulator (P2) --------------------------------------------------------------
class AreaKMCSimulator:
    """P2: N = 100 KMC with slow bond at N/2, theta = (delta, beta0, r); response = A1/N^2 at TAUS x DBETAS, 10 seeds."""
    NAMES = ("delta", "beta0", "r")
    LOWER, UPPER = (0.6, 0.22, 0.1), (2.0, 0.32, 1.0)
    TAUS = (400, 700, 1000, 1500, 2500)
    HELD = (550, 1200, 2000)
    DBETAS = (0.05, 0.1)
    N, N_SEEDS = 100, 10

    def __init__(self, workers=None, raw_dir=RAW / "p2"):
        self.workers = workers or int(os.environ.get("MU25_WORKERS", "14"))
        self.raw_dir = Path(raw_dir)
        self.points = [(db, t) for db in self.DBETAS for t in self.TAUS]
        self.names = [f"A1_db{db:g}_tau{t}" for db, t in self.points]
        self._caps = make_caps(self.NAMES, self.LOWER, self.UPPER, "phys371-stage25-kmc-area-N100", False,
                               {"N": self.N, "n_seeds": self.N_SEEDS, "taus": list(self.TAUS), "dbetas": list(self.DBETAS),
                                "driver": f"mutaco25.py {VERSION}"}, self.names)
        self.last = None

    @property
    def capabilities(self):
        return self._caps

    @staticmethod
    def args(theta, tau, db, seed, init, N=100, slow=True):
        """tasep2 arguments; same as stage 23 but without --series (area only) and with the slow bond optional."""
        delta, b0 = theta[0], theta[1]
        warm, per = m23.run_length(tau)
        a = [N, 1, 1, 0, 0, repr(float(delta)), 0, 0, seed, "--drive", repr(float(b0)), db, tau, "--periods", per,
             "--warm-periods", warm, "--blocks", m23.BLOCKS, "--init", init, "--phase-bins", 100]
        if slow:
            a += ["--slow-bond", N // 2, repr(float(theta[2]))]
        return a

    @staticmethod
    def read_area(path):
        """Signed area A1 (stroboscopic estimator) and its jackknife error from one run."""
        sm = drv.phase_summary(pa.read(str(path)), "stroboscopic")
        return sm["A1"], sm["A1_err"]

    def run_points(self, theta, points, seed, tag, N=100, slow=True):
        jobs = []
        for j, (db, tau) in enumerate(points):
            for k in range(self.N_SEEDS):
                jobs.append((j, k, tau, self.args(theta, tau, db, m23.mt_seed(seed, j, k), m23.INITS[k % 3], N, slow),
                             self.raw_dir / tag / f"p{j}_s{k}.csv"))
        jobs.sort(key=lambda x: -sum(m23.run_length(x[2])) * x[2])
        with ThreadPoolExecutor(max_workers=self.workers) as pool:
            list(pool.map(lambda jb: m23.run_task(jb[3], jb[4]), jobs))
        out = []
        for j in range(len(points)):
            a = np.array([self.read_area(self.raw_dir / tag / f"p{j}_s{k}.csv") for k in range(self.N_SEEDS)])
            ok = np.isfinite(a[:, 0])                      # seeds without two diagonal crossings give NaN (no loop): spec addendum A3
            v = a[ok, 0]
            if ok.sum() >= 3:
                sem = v.std(ddof=1) / math.sqrt(len(v))
                jk = math.sqrt(np.nanmean(a[ok, 1] ** 2) / len(v))
                out.append((float(v.mean()) / N ** 2, float(max(sem, jk)) / N ** 2))
            else:                                          # (almost) no seed has a loop: area 0 with the typical seed scatter
                typ = float(np.nanmean(np.abs(a[:, 1]))) if np.isfinite(a[:, 1]).any() else 1.0
                out.append((0.0, typ / math.sqrt(self.N_SEEDS) / N ** 2))
        return out

    def evaluate(self, theta, context=None):
        th = [float(v) for v in theta.detach().cpu().tolist()]
        seed = int(context.evaluation_seed) if context is not None else ROOT
        tag = f"{context.purpose}_{context.logical_index}_{context.repeat_index}" if context is not None else "noctx"
        t0 = time.time()
        out = self.run_points(th, self.points, seed, tag)
        self.last = {"theta": th, "seed": seed, "tag": tag, "y": [o[0] for o in out], "sem": [o[1] for o in out],
                     "wall_s": time.time() - t0}
        return result(torch.tensor(self.last["y"], dtype=theta.dtype, device=theta.device).contiguous(),
                      {"sem": self.last["sem"], "wall_s": self.last["wall_s"], "tag": tag})

    def held_out(self, theta, seed, tag):
        pts = [(db, t) for db in self.DBETAS for t in self.HELD]
        return self.run_points([float(v) for v in theta], pts, seed, tag)


# ---------------------------------------------------------------- search drivers -----------
def sobol_pts(seed, n, lower, upper):
    dim = len(lower)
    u = torch.quasirandom.SobolEngine(dim, scramble=True, seed=seed).draw(n, dtype=torch.float64)
    lo, hi = torch.tensor(lower, dtype=torch.float64), torch.tensor(upper, dtype=torch.float64)
    return (lo + u * (hi - lo)).numpy()


def bo_step(theta, mae, lower, upper, seed):
    """Scalar BO step: COPY of stage-23 bo_propose with the dimension generalised (SingleTaskGP on -MAE, qLogNEI, raw 64, restarts 4)."""
    from botorch.models import SingleTaskGP
    from botorch.models.transforms import Standardize
    from botorch.fit import fit_gpytorch_mll
    from botorch.acquisition.logei import qLogNoisyExpectedImprovement
    from botorch.optim import optimize_acqf
    from gpytorch.mlls import ExactMarginalLogLikelihood
    lo, hi = torch.tensor(lower, dtype=torch.float64), torch.tensor(upper, dtype=torch.float64)
    X = (torch.tensor(theta, dtype=torch.float64) - lo) / (hi - lo)
    Y = -torch.tensor(mae, dtype=torch.float64).unsqueeze(-1)
    torch.manual_seed(seed)
    gp = SingleTaskGP(X, Y, outcome_transform=Standardize(m=1))
    fit_gpytorch_mll(ExactMarginalLogLikelihood(gp.likelihood, gp))
    acq = qLogNoisyExpectedImprovement(gp, X_baseline=X, prune_baseline=True)
    bounds = torch.stack([torch.zeros(len(lower)), torch.ones(len(lower))]).to(torch.float64)
    cand, _ = optimize_acqf(acq, bounds=bounds, q=1, num_restarts=4, raw_samples=64)
    return (lo + cand[0] * (hi - lo)).numpy()


def sim_y(sim, th, tag="x", i=0, seed=ROOT):
    """y(theta) from a simulator as a list."""
    ctx = m23.context(tag, i, seed)
    return sim.evaluate(torch.tensor(list(th), dtype=torch.float64), ctx).values.tolist()


def mutaco_run(sim, ystar, root_seed):
    """MUTACO B40 on one target response; returns (result, intent)."""
    from mutaco.sequential_search.sequential_runner import run_sequential, SequentialRunnerConfig
    torch.set_num_threads(2)
    intent = m23.b40_intent(sim, ystar, root_seed)
    extra = os.environ.get("MU25_GP")                                    # extra declared GPFitConfig options (spec addendum A2)
    if extra:
        import dataclasses
        intent = dataclasses.replace(intent, gp_settings={**dict(intent.gp_settings), **json.loads(extra)})
    res = run_sequential(sim, config=SequentialRunnerConfig(intent=intent, device=torch.device("cpu")))
    return res, intent


def best_obs(theta, y, ystar):
    mae = np.mean(np.abs(np.asarray(y) - np.asarray(ystar)), axis=1)
    return int(np.argmin(mae)), mae


def p1_target(k, noise=0.0, root=ROOT):
    """One P1 target: y*, MUTACO, Sobol-40, scalar BO; metrics at each theta_hat. Writes data/P1_t<k>.json (resumable)."""
    path = DATA / (os.environ.get("MU25_TAG", "") + (f"P1n_t{k:02d}.json" if noise else f"P1_t{k:02d}.json"))
    if path.exists():
        return
    sim = ExactAreaSimulator(noise=noise)
    lo, hi = np.array(sim.LOWER), np.array(sim.UPPER)
    u = torch.quasirandom.SobolEngine(2, scramble=True, seed=root).draw(30, dtype=torch.float64).numpy()[k]
    tstar = lo + (0.1 + 0.8 * u) * (hi - lo)                    # inner 80 % of the domain
    ystar_exact = sim.values(tstar)
    ystar = sim.observe(tstar, root + k)                        # the target is itself an observation (noisy if noise > 0)
    hold_star = sim.held_out(tstar)
    t0 = time.time()
    out = {"noise": noise, "target": k, "theta_star": tstar.tolist(), "ystar": ystar, "methods": {}}
    seed = root + 1000 * (k + 1)
    res, intent = mutaco_run(sim, ystar, seed)
    out["mutaco_status"], out["mutaco_failure"] = str(res.status), res.failure_explanation
    sob_seed = m23.sobol_seed(intent)
    P40 = sobol_pts(sob_seed, 40, sim.LOWER, sim.UPPER)
    Y40 = np.array([sim.observe(p, seed) for p in P40])
    cands = {}
    out["n_obs_mutaco"] = len(res.observations)
    if res.recommendation is not None:
        cands["mutaco"] = np.array(res.recommendation.selected_theta.tolist())
    i, mae = best_obs(P40, Y40, ystar)
    cands["sobol40"] = P40[i]
    th, y = list(P40[:16]), [sim.observe(p, seed) for p in P40[:16]]       # BO: same first 16 points
    for r in range(24):
        mae_b = np.mean(np.abs(np.array(y) - np.array(ystar)), axis=1)
        p = bo_step(np.array(th), mae_b, sim.LOWER, sim.UPPER, seed + 100 + r)
        th.append(p); y.append(sim.observe(p, seed))
    i, _ = best_obs(th, y, ystar)
    cands["bo"] = np.array(th[i])
    for name, tb in cands.items():
        yb, hb = sim.values(tb), sim.held_out(tb)
        rng = hi - lo
        e_theta = float(np.max(np.abs(tb - tstar) / rng))
        e_A = float(np.sqrt(np.mean((np.array(hb) - np.array(hold_star)) ** 2) / np.mean(np.array(hold_star) ** 2)))
        out["methods"][name] = {"theta_hat": tb.tolist(), "e_theta": e_theta, "e_A": e_A,
                                "mae": float(np.mean(np.abs(np.array(yb) - np.array(ystar_exact)))),
                                "dtheta_range": ((tb - tstar) / rng).tolist()}
    out["wall_s"] = time.time() - t0
    json.dump(out, open(path, "w"), indent=1)
    print(f"P1 t{k}: {out['mutaco_status']} {({n: round(m['e_theta'], 3) for n, m in out['methods'].items()})} {out['wall_s']:.0f} s", flush=True)


def _vals_task(args):
    return ExactDesignSimulator().values(args)


def p3_target(k, noise=0.0, root=ROOT + 100):
    """One P3 target: MUTACO and Sobol-40 on the exact design problem (noise = relative synthetic noise), then the exact valley:
    global 13^3 grid (components) and a local 21^3 grid in +-0.15 range around theta* (extent), threshold 5 % of the response std."""
    from concurrent.futures import ProcessPoolExecutor
    from scipy import ndimage
    path = DATA / (f"P3n_t{k}.json" if noise else f"P3_t{k}.json")
    if path.exists():
        return
    sim = ExactDesignSimulator(noise=noise)
    lo, hi = np.array(sim.LOWER), np.array(sim.UPPER)
    u = torch.quasirandom.SobolEngine(3, scramble=True, seed=root).draw(4, dtype=torch.float64).numpy()[k]
    tstar = lo + (0.1 + 0.8 * u) * (hi - lo)
    ystar = sim.observe(tstar, root + k)
    ystar_exact = sim.values(tstar)
    seed = root + 1000 * (k + 1)
    t0 = time.time()
    res, intent = mutaco_run(sim, ystar, seed)
    P40 = sobol_pts(m23.sobol_seed(intent), 40, sim.LOWER, sim.UPPER)
    Y40 = np.array([sim.observe(p, seed) for p in P40])
    i, _ = best_obs(P40, Y40, ystar)
    out = {"noise": noise, "target": k, "theta_star": tstar.tolist(), "ystar": ystar, "mutaco_status": str(res.status),
           "mutaco_failure": res.failure_explanation, "n_obs_mutaco": len(res.observations), "methods": {}}
    cands = {"sobol40": P40[i]}
    if res.recommendation is not None:
        cands["mutaco"] = np.array(res.recommendation.selected_theta.tolist())
    with ProcessPoolExecutor(max_workers=8) as pool:
        g = [np.linspace(a, b, 13) for a, b in zip(lo, hi)]
        pts = [(x, y_, z) for x in g[0] for y_ in g[1] for z in g[2]]
        grid = np.array(list(pool.map(_vals_task, pts, chunksize=16))).reshape(13, 13, 13, 8)
        sd = grid.reshape(-1, 8).std(axis=0)
        gl = [np.linspace(max(a, t - 0.15 * (b - a)), min(b, t + 0.15 * (b - a)), 21) for a, b, t in zip(lo, hi, tstar)]
        ptsl = [(x, y_, z) for x in gl[0] for y_ in gl[1] for z in gl[2]]
        local = np.array(list(pool.map(_vals_task, ptsl, chunksize=16))).reshape(21, 21, 21, 8)
    for name, tb in cands.items():
        yb = sim.values(tb)
        out["methods"][name] = {"theta_hat": tb.tolist(), "dtheta_range": ((tb - tstar) / (hi - lo)).tolist(),
                                "mae_norm": float(np.mean(np.abs(np.array(yb) - np.array(ystar_exact)) / sd))}
    thr = 0.05
    m_glob = np.mean(np.abs(grid - np.array(ystar_exact)) / sd, axis=-1) <= thr
    m_loc = np.mean(np.abs(local - np.array(ystar_exact)) / sd, axis=-1) <= thr
    ext = [float((np.ptp(idx[:, a]) * (gl[a][1] - gl[a][0])) / (hi[a] - lo[a])) if len(idx) else 0.0
           for a, idx in [(a, np.argwhere(m_loc)) for a in range(3)]]
    _, nloc = ndimage.label(m_loc)
    out["valley"] = {"threshold": thr, "n_cells_local": int(m_loc.sum()), "extent_range": ext, "components": int(nloc),
                     "global_cells_13": int(m_glob.sum()), "global_min_mae": float((np.mean(np.abs(grid - np.array(ystar_exact)) / sd, axis=-1)).min())}
    out["wall_s"] = time.time() - t0
    json.dump(out, open(path, "w"), indent=1)
    print(f"P3 t{k}: {out['mutaco_status']} {({n: round(m['mae_norm'], 4) for n, m in out['methods'].items()})} extent {np.round(ext, 3)} comps {nloc} {out['wall_s']:.0f} s", flush=True)


def p2_target(k):
    """P2 target: MUTACO B40 and Sobol-40 on the KMC area problem (N = 100); fresh held-out check at each theta_hat."""
    path = DATA / f"P2_t{k}.json"
    if path.exists():
        return
    tstar = [(0.8, 0.29, 0.7), (1.2, 0.26, 0.5)][k]
    sim = AreaKMCSimulator()
    seed = ROOT + 5000 + 100 * k
    t0 = time.time()
    tgt = sim.evaluate(torch.tensor(tstar, dtype=torch.float64), m23.context("target", k, seed + 1)); tgt = sim.last
    hold_star = sim.held_out(tstar, seed + 2, f"heldstar_{k}")
    res, intent = mutaco_run(sim, tgt["y"], seed)
    out = {"target": k, "theta_star": list(tstar), "ystar": tgt["y"], "ystar_sem": tgt["sem"], "hold_star": hold_star,
           "mutaco_status": str(res.status), "mutaco_failure": res.failure_explanation, "methods": {}}
    obs_th = [o.theta.tolist() for o in res.observations]
    obs_y = [o.response_physical.tolist() for o in res.observations]
    cands = {}
    if res.recommendation is not None:
        cands["mutaco"] = res.recommendation.selected_theta.tolist()
    sob_th = [t for t, o in zip(obs_th, res.observations) if o.phase.value.startswith("init")][:16]
    i = int(np.argmin(np.mean(np.abs(np.array(obs_y) - np.array(tgt["y"])), axis=1)))
    cands["best_observed_of_mutaco_run"] = obs_th[i]
    rng = np.array(sim.UPPER) - np.array(sim.LOWER)
    for j, (name, tb) in enumerate(cands.items()):
        fr = sim.evaluate(torch.tensor(tb, dtype=torch.float64), m23.context("fresh", 10 * k + j, seed + 10 + j)); fresh = sim.last
        hb = sim.held_out(tb, seed + 20 + j, f"held_{k}_{name}")
        a = np.array([h[0] for h in hb]); a0 = np.array([h[0] for h in hold_star])
        ea = np.array([h[1] for h in hb]); ea0 = np.array([h[1] for h in hold_star])
        e_A = float(np.sqrt(np.mean((a - a0) ** 2) / np.mean(a0 ** 2)))
        e_A_err = float(np.sqrt(np.mean(ea ** 2 + ea0 ** 2)) / math.sqrt(np.mean(a0 ** 2)) / math.sqrt(len(a)))
        out["methods"][name] = {"theta_hat": list(tb), "dtheta_range": ((np.array(tb) - np.array(tstar)) / rng).tolist(),
                                "fresh_mae": float(np.mean(np.abs(np.array(fresh["y"]) - np.array(tgt["y"])))),
                                "e_A": e_A, "e_A_err_noise": e_A_err}
    out["n_obs"] = len(res.observations)
    out["observations"] = [{"theta": t, "y": y} for t, y in zip(obs_th, obs_y)]
    out["wall_s"] = time.time() - t0
    json.dump(out, open(path, "w"), indent=1)
    print(f"P2 t{k}: {out['mutaco_status']} {({n: np.round(m['dtheta_range'], 3).tolist() for n, m in out['methods'].items()})} {out['wall_s']:.0f} s", flush=True)


def p2b_target(k, which):
    """Addendum A7: second KMC target. which = 'mutaco' (B40) or 'base' (scalar BO, then Sobol-40 extra points). One JSON per process."""
    path = DATA / f"P2b_t{k}_{which}.json"
    if path.exists():
        return
    tstar = (1.5, 0.25, 0.35)
    sim = AreaKMCSimulator(raw_dir=RAW / f"p2b_{which}")
    seed = ROOT + 5000 + 100 * k
    deadline = float(os.environ.get("MU25_DEADLINE", "0"))              # epoch seconds; Sobol extra points skipped after it
    t0 = time.time()
    tgt = sim.evaluate(torch.tensor(tstar, dtype=torch.float64), m23.context("target", k, seed + 1)); tgt = sim.last
    ystar = tgt["y"]
    hold_star = sim.held_out(tstar, seed + 2, f"heldstar_{k}_{which}")
    lo, hi = np.array(sim.LOWER), np.array(sim.UPPER)
    rng = hi - lo
    out = {"target": k, "theta_star": list(tstar), "ystar": ystar, "ystar_sem": tgt["sem"], "hold_star": hold_star, "methods": {}}
    cands = {}
    if which == "mutaco":
        res, intent = mutaco_run(sim, ystar, seed)
        out["mutaco_status"], out["mutaco_failure"] = str(res.status), res.failure_explanation
        out["n_obs"] = len(res.observations)
        out["observations"] = [{"theta": o.theta.tolist(), "y": o.response_physical.tolist()} for o in res.observations]
        if res.recommendation is not None:
            cands["mutaco"] = res.recommendation.selected_theta.tolist()
    else:
        intent = m23.b40_intent(sim, ystar, seed)
        P40 = sobol_pts(m23.sobol_seed(intent), 40, sim.LOWER, sim.UPPER)
        th, y = [], []
        for j, p in enumerate(P40[:16]):
            sim.evaluate(torch.tensor(p, dtype=torch.float64), m23.context("base", j, seed + 100 + j)); th.append(p); y.append(sim.last["y"])
        sob_th, sob_y = list(th), list(y)
        for r in range(24):
            mae_b = np.mean(np.abs(np.array(y) - np.array(ystar)), axis=1)
            p = bo_step(np.array(th), mae_b, sim.LOWER, sim.UPPER, seed + 300 + r)
            sim.evaluate(torch.tensor(p, dtype=torch.float64), m23.context("base", 16 + r, seed + 400 + r)); th.append(p); y.append(sim.last["y"])
            out["n_bo"] = len(th)
        i, _ = best_obs(th, y, ystar)
        cands["bo"] = list(th[i])
        out["observations"] = [{"theta": np.asarray(t).tolist(), "y": v} for t, v in zip(th, y)]
        json.dump(out | {"partial": True, "bo_theta_hat": cands["bo"]}, open(path.with_suffix(".partial"), "w"), indent=1)
        n_sob = 16
        for j, p in enumerate(P40[16:]):
            if deadline and time.time() > deadline:
                break
            sim.evaluate(torch.tensor(p, dtype=torch.float64), m23.context("base", 40 + j, seed + 500 + j)); sob_th.append(p); sob_y.append(sim.last["y"]); n_sob += 1
        out["n_sobol"] = n_sob
        if n_sob == 40:
            i, _ = best_obs(sob_th, sob_y, ystar)
            cands["sobol40"] = list(np.asarray(sob_th[i]))
        else:
            out["sobol40"] = f"not run: cap reached after {n_sob} points"
    for j, (name, tb) in enumerate(cands.items()):
        tb = np.asarray(tb, dtype=float)
        sim.evaluate(torch.tensor(tb, dtype=torch.float64), m23.context("fresh", 10 * k + j, seed + 10 + j)); fresh = sim.last
        hb = sim.held_out(tb.tolist(), seed + 20 + j, f"held_{k}_{name}")
        a = np.array([h[0] for h in hb]); a0 = np.array([h[0] for h in hold_star])
        ea = np.array([h[1] for h in hb]); ea0 = np.array([h[1] for h in hold_star])
        e_A = float(np.sqrt(np.mean((a - a0) ** 2) / np.mean(a0 ** 2)))
        e_A_err = float(np.sqrt(np.mean(ea ** 2 + ea0 ** 2)) / math.sqrt(np.mean(a0 ** 2)) / math.sqrt(len(a)))
        d = np.abs(np.array(fresh["y"]) - np.array(ystar))
        mae_err = float(np.sqrt(np.sum(np.array(fresh["sem"]) ** 2 + np.array(tgt["sem"]) ** 2)) / len(d))
        out["methods"][name] = {"theta_hat": tb.tolist(), "dtheta_range": ((tb - np.array(tstar)) / rng).tolist(),
                                "fresh_mae": float(d.mean()), "fresh_mae_err": mae_err, "e_A": e_A, "e_A_err": e_A_err}
    out["wall_s"] = time.time() - t0
    json.dump(out, open(path, "w"), indent=1)
    print(f"P2b t{k} {which}: {({n: np.round(m['dtheta_range'], 3).tolist() for n, m in out['methods'].items()})} {out['wall_s']:.0f} s", flush=True)


# ---------------------------------------------------------------- tests --------------------
def write_test(lines):
    (DATA / "test_report_partial.md").write_text("\n".join(lines) + "\n")


def tests_basic():
    """E1, E2, E3 (exact simulator checks) and K1 (KMC area reader against exact, N = 5)."""
    rows = []
    # E1: vs stage-14 floquet_phase (delta = 1)
    d = 0.0
    for N, b0, db, tau in ((4, 0.275, 0.1, 20.0), (5, 0.275, 0.1, 60.0), (5, 0.25, 0.05, 25.0), (5, 0.3, 0.1, 150.0), (6, 0.275, 0.1, 72.0), (5, 0.22, 0.1, 100.0)):
        a = exact_loop(N, 1.0, b0, db, tau)["A1"]
        b = xn.floquet_phase(N, b0, db, tau)["A1"]
        d = max(d, abs(a - b))
    rows.append(("E1", "A1 vs stage-14 floquet_phase, 6 points", "max diff <= 1e-12", f"{d:.2e}", d <= 1e-12))
    # E2: delta != 1 against stage-22 exact_lk
    lk = _load("exact_lk_s22", "22) Two Species Appendix/exact_lk.py")
    d2 = 0.0
    for dl, b0, db, tau in ((0.6, 0.275, 0.1, 40.0), (2.0, 0.25, 0.1, 80.0)):
        F = lk.floquet(4, b0, db, tau, delta=dl)
        A1, _, _ = ex.lobe_areas(F["n1"], F["n2"])
        d2 = max(d2, abs(exact_loop(4, dl, b0, db, tau)["A1"] - A1))
    rows.append(("E2", "A1 at delta = 0.6, 2 vs stage-22 exact_lk (N = 4)", "diff <= 1e-9", f"{d2:.2e}", d2 <= 1e-9))
    # E3: determinism
    s = ExactAreaSimulator()
    same = s.values((1.1, 0.27)) == s.values((1.1, 0.27))
    rows.append(("E3", "same theta twice", "bit-identical", str(same), same))
    # K1: KMC area reader vs exact at N = 5
    sim = AreaKMCSimulator(workers=14, raw_dir=RAW / "k1")
    ok, vals = True, []
    for tau in (60, 100):
        for db in (0.1,):
            ex_a = exact_loop(5, 1.0, 0.275, db, tau)["A1"]
            jobs = [(tau, sim.args((1.0, 0.275), tau, db, m23.mt_seed(777, tau, k), m23.INITS[k % 3], N=5, slow=False),
                     RAW / "k1" / f"t{tau}_s{k}.csv") for k in range(10)]
            with ThreadPoolExecutor(max_workers=10) as pool:
                list(pool.map(lambda jb: m23.run_task(jb[1], jb[2]), jobs))
            a = np.array([sim.read_area(j[2]) for j in jobs])
            m, e = a[:, 0].mean(), max(a[:, 0].std(ddof=1) / math.sqrt(10), math.sqrt(np.mean(a[:, 1] ** 2) / 10))
            z = (m - ex_a) / e
            vals.append(f"tau={tau}: KMC {m:.4f} +- {e:.4f}, exact {ex_a:.4f}, z = {z:+.1f}")
            ok = ok and abs(z) <= 3 and np.sign(m) == np.sign(ex_a)
    rows.append(("K1", "KMC A1 (N = 5, 10 seeds) vs exact, tau/N = 12, 20", "within 3 sigma, same sign", "; ".join(vals), ok))
    lines = ["| test | what | expected | measured | result |", "|---|---|---|---|---|"]
    lines += [f"| {r[0]} | {r[1]} | {r[2]} | {r[3]} | {'pass' if r[4] else 'FAIL'} |" for r in rows]
    write_test(lines)
    print("\n".join(lines))


if __name__ == "__main__":
    cmd = sys.argv[1]
    if cmd == "tests":
        tests_basic()
    elif cmd == "p1":
        p1_target(int(sys.argv[2]), float(sys.argv[3]) if len(sys.argv) > 3 else 0.0, int(sys.argv[4]) if len(sys.argv) > 4 else ROOT)
    elif cmd == "p2":
        p2_target(int(sys.argv[2]))
    elif cmd == "p2b":
        p2b_target(int(sys.argv[2]), sys.argv[3])
    elif cmd == "p3":
        p3_target(int(sys.argv[2]), float(sys.argv[3]) if len(sys.argv) > 3 else 0.0)
    else:
        raise SystemExit(__doc__)
