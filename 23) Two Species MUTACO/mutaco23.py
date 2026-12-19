"""mutaco23.py - stage 23: the driven bridge as a MUTACO inverse problem (MUTACO_2SPECIES.md).

Adapter class Bridge23Simulator (MUTACO simulator protocol: capabilities + evaluate(theta, context)) and the
run drivers of steps S1 (M1, M2, timing), S2 (forward responses + central differences), S3 (B40 search).
KMC = folder-6 tasep2.exe v1.3 by relative path. Spread and run reader from stage 15 protA.py, half-period
indexing from stage 16 protB.py (imported read-only); P_f rule copied from stage 21 newideas.tg_run.
Run with the MUTACO venv:  ..\\.venv_mutaco\\Scripts\\python mutaco23.py s1 | s2 | s3
"""
import os
for _v in ("OMP_NUM_THREADS", "MKL_NUM_THREADS", "OPENBLAS_NUM_THREADS"):
    os.environ[_v] = "1"                                    # project rules: single-threaded numerics
import sys
import json
import math
import time
import hashlib
import subprocess
import importlib.util
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import numpy as np
import torch

sys.dont_write_bytecode = True
VERSION = "0.2"
HERE = Path(__file__).resolve().parent
CODE = HERE.parent
DATA = HERE / "data"
RAW = DATA / "raw"


def _load(name, rel):
    """Import another stage's module by relative path, read-only."""
    spec = importlib.util.spec_from_file_location(name, CODE / rel)
    m = importlib.util.module_from_spec(spec)
    sys.modules[name] = m
    spec.loader.exec_module(m)
    return m


pa = _load("protA_s15", "15) Two Species Drive Amplitude/protA.py")       # one_run (spread), read
pb = _load("protB_s16", "16) Two Species Drive Protocols B/protB.py")     # series, half_index, favoured, hnum
cr = pa.cr                                                                 # stage 13 cround (exe, headers)
EXE = cr.EXE                                                               # folder-6 tasep2.exe (v1.3)

# ---------------------------------------------------------------- constants (spec §B) -----
N = 100                                     # lattice size (quick mode)
BOND = N // 2                               # slow bond b = N/2
INITS = ("empty", "all1", "all2")           # initial configurations, cycled over the seeds
N_SEEDS = 10                                # seeds per point (F3 change; S1 used 3)
Q_POINTS = ((0.1, 2240),)                   # points whose P_f channel is replaced by <|n1-n2|>/N (F3: P_f saturated at 1)
TAUS = (220, 390, 700, 1250, 2240)          # response tau grid = stage-16 Q1 points (spec F2 fix 2)
DBETAS = (0.05, 0.1)                        # drive amplitudes
SP1_TAUS = (190, 360, 690, 1340, 1860)      # M2(a) grid = stage-15 SP1 points (Delta beta = 0.1)
NAMES = ("delta", "beta0", "r")             # theta order: swap rate, mean exit rate, slow-bond rate
LOWER = (0.6, 0.22, 0.4)                    # domain (spec §B)
UPPER = (2.0, 0.32, 1.0)
THETA_STAR = (0.8, 0.29, 0.7)               # hidden target
S2_POINTS = (THETA_STAR, (1.0, 0.275, 0.9), (1.5, 0.25, 0.55))
H = (0.14, 0.010, 0.06)                     # central-difference steps = 10 % of each range
ROOT_SEED = 2_300_000                       # MUTACO root seed and base of our own context seeds
BLOCKS = 20                                 # blocks per run (spread jackknife)
WORKERS = int(os.environ.get("MU23_WORKERS", "14"))   # KMC processes per call (no effect on results: seeds are per task)


def run_length(tau):
    """T = max(200 tau, 2e5) in whole periods (multiple of BLOCKS); warm-up >= 20 periods and >= 5e4."""
    periods = int(math.ceil(max(200.0, 2e5 / tau) / BLOCKS) * BLOCKS)
    warm = int(max(20, math.ceil(5e4 / tau)))
    return warm, periods


def task_args(theta, tau, db, seed, init):
    """tasep2 arguments for one run: alpha1 = alpha2 = 1, delta positional, square drive, slow bond at N/2."""
    delta, b0, r = theta
    warm, per = run_length(tau)
    return [N, 1, 1, 0, 0, repr(float(delta)), 0, 0, seed, "--drive", repr(float(b0)), db, tau,
            "--periods", per, "--warm-periods", warm, "--blocks", BLOCKS, "--series", 2 * per,
            "--init", init, "--phase-bins", 100, "--slow-bond", BOND, repr(float(r))]


def mt_seed(eval_seed, j, k):
    """MT seed of point j, seed index k, derived from the MUTACO context seed (sha256, < 2^31)."""
    h = hashlib.sha256(f"stage23:{eval_seed}:{j}:{k}".encode()).digest()
    return int.from_bytes(h[:4], "big") % (2 ** 31 - 1) + 1


def run_task(args, path):
    """Run tasep2 at normal priority; file = header lines (driver, source hash, args, build) + program output."""
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = str(path) + ".tmp"
    subprocess.run([EXE] + [str(a) for a in args] + ["--out", tmp], check=True,
                   stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
    with open(tmp) as f:
        body = f.read()
    head = (f"# driver = mutaco23.py {VERSION}\n# tasep2_c_sha256 = {cr.sha256(cr.TASEP2_C)}\n"
            f"{cr.run_args_text(args)}\n{cr.build_line(EXE)}\n")
    with open(path, "w", newline="\n") as f:
        f.write(head + body)
    os.remove(tmp)
    return path


# ---------------------------------------------------------------- observables ------------
def pf_hits(t, d, tau, t_warm):
    """Follow hits per half-period: half ending at half end k (k >= 1) started at k-1 with favoured sign
    favoured(k-1) (stage-16 convention: s = +1, species 1 favoured, first)."""
    ok, k = pb.half_index(t, t_warm, tau)
    ke, m_end = k[ok], d[ok]
    sel = ke >= 1
    fav = pb.favoured(ke[sel] - 1)
    m_end = m_end[sel]
    # BEGIN COPY 21) Two Species New Ideas/newideas.py tg_run (follow rule: end sign = favoured; ties 1/2)
    hit = (np.sign(m_end) == fav) + 0.5 * (m_end == 0)
    # END COPY
    return hit.astype(float)


def read_run(path, tau):
    """Per-run spread (protA.one_run, 100 phase points, project rules §2) and follow hits."""
    out = pa.read(str(path))
    r = pa.one_run(out, N)
    t, n1, n2 = pb.series(out)
    hits = pf_hits(t, n1 - n2, tau, pb.hnum(out, "t_warm"))
    return {"spread": r["spread"], "spread_err": r["spread_err"], "hits": hits, "Q": r["Q"],
            "J": {q[0]: float(q[1]) for q in out["current"][1] if q[0] in ("J1_exit", "J2_exit")}}


def pool_point(runs):
    """Seed mean and error of spread (protA.pool_runs rule) and P_f (protB.pool_switch rule:
    max of binomial and seed sem). Returns (spread, spread_err, Pf, Pf_err, n_halves)."""
    s = np.array([x["spread"] for x in runs])
    es = s.std(ddof=1) / math.sqrt(len(s))
    eb = math.sqrt(np.mean([x["spread_err"] ** 2 for x in runs])) / math.sqrt(len(s))
    ps = np.array([x["hits"].mean() for x in runs])
    n = int(sum(x["hits"].size for x in runs))
    p = float(ps.mean())
    ep = max(math.sqrt(max(p * (1 - p), 0.0) / n), ps.std(ddof=1) / math.sqrt(len(ps)))
    return float(s.mean()), float(max(es, eb)), p, float(ep), n


def pool_q(runs):
    """Seed mean and sem of the order parameter Q = <|n1 - n2|>/N (protA.one_run, stroboscopic)."""
    q = np.array([x["Q"] for x in runs])
    return float(q.mean()), float(q.std(ddof=1) / math.sqrt(len(q)))


# ---------------------------------------------------------------- MUTACO adapter ---------
class Bridge23Simulator:
    """Two-species bridge (driven, slow bond, swap rate) as a stochastic MUTACO simulator.

    theta = (delta, beta0, r); response = [spread/N at (db, tau) for db, tau] + [P_f at (db, tau)],
    each the mean over n_seeds seeds; P_f at q_points replaced by <|n1-n2|>/N. The context seed fixes all MT seeds."""

    def __init__(self, taus=TAUS, dbetas=DBETAS, workers=WORKERS, raw_dir=RAW, n_seeds=N_SEEDS, q_points=Q_POINTS,
                 lower=LOWER, upper=UPPER):
        from mutaco.types import ParameterAxis, ParameterSpec, ResponseAxis, ResponseSpec
        from mutaco.simulator import SimulatorCapabilities
        self.taus, self.dbetas, self.workers, self.raw_dir = tuple(taus), tuple(dbetas), workers, Path(raw_dir)
        self.lower, self.upper = tuple(lower), tuple(upper)                 # MUTACO search domain (wide r in spec §I)
        self.points = [(db, tau) for db in self.dbetas for tau in self.taus]
        self.n_seeds, self.q_points = int(n_seeds), tuple(q for q in q_points if q in self.points)
        names = [f"spreadN_db{db:g}_tau{tau}" for db, tau in self.points] + \
                [(f"Qabs_db{db:g}_tau{tau}" if (db, tau) in self.q_points else f"Pf_db{db:g}_tau{tau}")
                 for db, tau in self.points]
        self._caps = SimulatorCapabilities(
            parameter_spec=ParameterSpec(tuple(ParameterAxis(n, lo, hi) for n, lo, hi in zip(NAMES, self.lower, self.upper))),
            response_spec=ResponseSpec(tuple(ResponseAxis(n) for n in names)),
            simulator_identity="phys371-stage23-bridge-tasep2-v1.3",
            deterministic=False, supports_context=True,
            definition_metadata={"N": N, "slow_bond": BOND, "alpha": 1.0, "inits": list(INITS), "n_seeds": self.n_seeds,
                                 "Q_points": [list(q) for q in self.q_points],
                                 "taus": list(self.taus), "dbetas": list(self.dbetas),
                                 "run_length": "T=max(200tau,2e5); warm>=20 periods and >=5e4",
                                 "driver": f"mutaco23.py {VERSION}"})
        self.names = names
        self.last = None

    @property
    def capabilities(self):
        return self._caps

    def evaluate(self, theta, context=None):
        """Run the n_seeds x len(points) KMC tasks (longest first, `workers` processes), return the 20-vector."""
        from mutaco.simulator import SimulationResult
        th = tuple(float(x) for x in theta.detach().cpu().tolist())
        seed = int(context.evaluation_seed) if context is not None else ROOT_SEED
        tag = (f"{context.purpose}_{context.logical_index}_{context.repeat_index}" if context is not None
               else "noctx")
        jobs = []
        for j, (db, tau) in enumerate(self.points):
            for k in range(self.n_seeds):
                init = INITS[k % len(INITS)]
                jobs.append((j, k, tau, task_args(th, tau, db, mt_seed(seed, j, k), init),
                             self.raw_dir / tag / f"p{j}_s{k}.csv"))
        jobs.sort(key=lambda x: -sum(run_length(x[2])) * x[2])          # longest-processing-time first
        t0 = time.time()
        with ThreadPoolExecutor(max_workers=self.workers) as pool:
            list(pool.map(lambda jb: run_task(jb[3], jb[4]), jobs))
        wall = time.time() - t0
        runs = {}
        for j, k, tau, _, path in jobs:
            runs.setdefault(j, {})[k] = read_run(path, tau)
        pooled = [pool_point([runs[j][k] for k in range(self.n_seeds)]) for j in range(len(self.points))]
        qs = [pool_q([runs[j][k] for k in range(self.n_seeds)]) for j in range(len(self.points))]
        second = [qs[j] if pt in self.q_points else (pooled[j][2], pooled[j][3]) for j, pt in enumerate(self.points)]
        y = [p[0] / N for p in pooled] + [v for v, _ in second]
        e = [p[1] / N for p in pooled] + [ev for _, ev in second]
        self.last = {"theta": th, "seed": seed, "tag": tag, "y": y, "sem": e, "wall_s": wall,
                     "spread": [p[0] for p in pooled], "spread_err": [p[1] for p in pooled],
                     "Pf": [p[2] for p in pooled], "Pf_err": [p[3] for p in pooled],
                     "Q": [q[0] for q in qs], "Q_err": [q[1] for q in qs],
                     "J": [[float(np.mean([runs[j][k]["J"][s] for j in range(len(self.points))])) for s in ("J1_exit", "J2_exit")]
                           for k in range(self.n_seeds)]}              # per seed: period-mean J1, J2 averaged over the drive points
        log_call(self, self.last)
        values = torch.tensor(y, dtype=theta.dtype, device=theta.device).contiguous()
        return SimulationResult(values, {"sem": [float(v) for v in e], "wall_s": float(wall), "tag": tag})


def context(purpose, i, seed):
    from mutaco.simulator import SimulationContext
    return SimulationContext(scientific_run_id="stage23", purpose=purpose, logical_index=i,
                             repeat_index=0, evaluation_seed=int(seed))


def call(sim, theta, purpose, i, seed):
    """One adapter call outside MUTACO (S1, S2, target, assessment); returns sim.last."""
    sim.evaluate(torch.tensor(theta, dtype=torch.float64), context(purpose, i, seed))
    return sim.last


# ---------------------------------------------------------------- output -----------------
def header_lines(title):
    return [f"# {title}", f"# mutaco23.py {VERSION}; KMC {EXE} (tasep2 v1.3, gcc -O2 -std=c11 -Wall -Wextra -lm)",
            f"# N = {N}, alpha = 1, slow bond {BOND}, inits {INITS} cycled, {N_SEEDS} seeds (S1: 3), T = max(200 tau, 2e5), warm >= 20 periods and >= 5e4",
            "# response = seed mean; sem = max(seed sem, block/binomial error) (protA / protB rules)"]


def log_call(sim, rec):
    """Append one call to data/calls_log.csv (all adapter calls, any step)."""
    path = DATA / "calls_log.csv"
    new = not path.exists()
    DATA.mkdir(parents=True, exist_ok=True)
    with open(path, "a", newline="\n") as f:
        if new:
            f.write("\n".join(header_lines("all adapter calls (one row per call)")) + "\n")
            f.write("tag,seed,wall_s,grid," + ",".join(NAMES) + ",y_json,sem_json\n")
        grid = f"taus{'-'.join(map(str, sim.taus))}_db{'-'.join(f'{d:g}' for d in sim.dbetas)}"
        f.write(f"{rec['tag']},{rec['seed']},{rec['wall_s']:.1f},{grid}," + ",".join(f"{x:.6g}" for x in rec["theta"])
                + ",\"" + json.dumps([round(v, 7) for v in rec["y"]]) + "\",\"" + json.dumps([round(v, 7) for v in rec["sem"]]) + "\"\n")


def write_rows(path, title, cols, rows):
    with open(path, "w", newline="\n") as f:
        f.write("\n".join(header_lines(title)) + "\n" + ",".join(cols) + "\n")
        for r in rows:
            f.write(",".join(f"{v:.7g}" if isinstance(v, float) else str(v) for v in r) + "\n")


def save_json(path, obj):
    with open(path, "w", newline="\n") as f:
        json.dump(obj, f, indent=1)


# ---------------------------------------------------------------- S1: M1, M2, timing -----
def q1_pf_reference():
    """P_f from the stage-16 Q1 raw runs (same reader), at the response points; (Pf, err) per point."""
    ref = []
    for db, tau in [(db, tau) for db in DBETAS for tau in TAUS]:
        runs = []
        for k in range(3):
            p = CODE / "16) Two Species Drive Protocols B" / "data" / "q1" / f"Q1_N100_db{db:g}_tau{tau}_s{k}.csv"
            o = pb.read(str(p))
            t, n1, n2 = pb.series(o)
            h = pf_hits(t, n1 - n2, tau, pb.hnum(o, "t_warm"))
            runs.append({"spread": np.nan, "spread_err": 0.0, "hits": h})
        _, _, pf, epf, n = pool_point(runs)
        ref.append((db, tau, pf, epf, n))
    return ref


def sp1_spread_reference():
    rows = pa_read_csv(CODE / "15) Two Species Drive Amplitude" / "data" / "SP1_summary.csv")
    out = {}
    for r in rows:
        if abs(r["dbeta"] - 0.1) < 1e-9 and int(r["tau"]) in SP1_TAUS:
            out[int(r["tau"])] = (r["spread"], r["spread_err"])
    return out


def zscore(a, ea, b, eb):
    """(a - b) / combined error; 0 when both errors vanish and a = b (e.g. P_f = 1 exactly)."""
    e = math.hypot(ea, eb)
    return (a - b) / e if e > 0 else (0.0 if a == b else math.inf)


def pa_read_csv(path):
    with open(path) as f:
        lines = [l.strip() for l in f if l.strip() and not l.startswith("#")]
    cols = lines[0].split(",")
    return [dict(zip(cols, (float(x) for x in l.split(",")))) for l in lines[1:]]


def s1():
    """M1 (same theta + seed twice), M2 (a: spread vs SP1; b: P_f vs Q1), time one call."""
    base = (1.0, 0.275, 1.0)
    sim = Bridge23Simulator(n_seeds=3, q_points=())                 # S1 as run (3 seeds, all P_f)
    a = call(sim, base, "S1", 0, ROOT_SEED + 101)
    b = call(sim, base, "S1", 0, ROOT_SEED + 101)
    simsp = Bridge23Simulator(taus=SP1_TAUS, dbetas=(0.1,), n_seeds=3, q_points=())
    c = call(simsp, base, "S1sp1", 0, ROOT_SEED + 102)
    res = {"M1_identical": bool(a["y"] == b["y"]), "M1_max_abs_diff": float(np.max(np.abs(np.subtract(a["y"], b["y"])))),
           "wall_call_s": [a["wall_s"], b["wall_s"]], "wall_sp1_call_s": c["wall_s"], "call_a": a, "call_sp1": c}
    sp1 = sp1_spread_reference()
    m2a = [(tau, c["spread"][i], c["spread_err"][i], sp1[tau][0], sp1[tau][1],
            zscore(c["spread"][i], c["spread_err"][i], sp1[tau][0], sp1[tau][1])) for i, tau in enumerate(SP1_TAUS)]
    q1 = q1_pf_reference()
    m2b = [(db, tau, a["Pf"][i], a["Pf_err"][i], pf, epf, zscore(a["Pf"][i], a["Pf_err"][i], pf, epf))
           for i, (db, tau, pf, epf, n) in enumerate(q1)]
    res["M2a"], res["M2b"] = m2a, m2b
    save_json(DATA / "S1_results.json", res)
    write_rows(DATA / "M2_comparison.csv", "M2: adapter at (1, 0.275, 1) vs SP1 spread (a) and Q1 P_f (b)",
               ["part", "dbeta", "tau", "ours", "ours_err", "ref", "ref_err", "z"],
               [("a", 0.1, t, x, ex, r, er, z) for t, x, ex, r, er, z in m2a] +
               [("b", db, t, x, ex, r, er, z) for db, t, x, ex, r, er, z in m2b])
    zs = [m[-1] for m in m2a] + [m[-1] for m in m2b]
    print(f"S1: M1 identical={res['M1_identical']}; call wall {a['wall_s']:.0f}/{b['wall_s']:.0f} s; "
          f"M2 max|z|={max(abs(z) for z in zs):.2f}, n(|z|>2)={sum(abs(z) > 2 for z in zs)}/{len(zs)}")


# ---------------------------------------------------------------- S2: forward + sensitivity
def s2_plan():
    """21 calls: per point, centre then (+h, -h) for delta, beta0, r."""
    plan = []
    for ip, p in enumerate(S2_POINTS):
        plan.append((ip, "centre", 0, p))
        for jp in range(3):
            for sgn in (+1, -1):
                q = list(p); q[jp] += sgn * H[jp]
                plan.append((ip, NAMES[jp], sgn, tuple(q)))
    return plan


def s2_partial():
    """Finished 10-seed S2 calls saved at a STOP (data/S2_partial.csv, calls_log format) -> {call index: record}."""
    p = DATA / "S2_partial.csv"
    if not p.exists():
        return {}
    import csv
    out = {}
    for r in csv.reader(l for l in open(p) if not l.startswith("#")):
        if r[0].startswith("S2_") and r[0] != "tag":
            out[int(r[0].split("_")[1])] = {"tag": r[0], "seed": int(r[1]), "wall_s": float(r[2]),
                                            "theta": tuple(float(x) for x in r[4:7]),
                                            "y": json.loads(r[7]), "sem": json.loads(r[8])}
    return out


def s2():
    sim = Bridge23Simulator()
    rows, t0 = [], time.time()
    done = s2_partial()
    for i, (ip, par, sgn, th) in enumerate(s2_plan()):
        rec = done.get(i) or call(sim, th, "S2", i, ROOT_SEED + 1000 + i)        # resume: reuse finished calls
        rows.append([i, ip, par, sgn] + list(th) + [rec["wall_s"]] + rec["y"] + rec["sem"])
        print(f"  S2 {i + 1}/21 {par}{'+' if sgn > 0 else '-' if sgn < 0 else ''} wall {rec['wall_s']:.0f} s", flush=True)
    write_rows(DATA / "S2_calls.csv", "S2 forward responses and central differences (21 calls; y then sem, spec §C.2)",
               ["call", "point", "param", "sign"] + list(NAMES) + ["wall_s"] + sim.names + ["sem_" + n for n in sim.names], rows)
    print(f"S2: 21 calls, {time.time() - t0:.0f} s wall")


# ---------------------------------------------------------------- S3: MUTACO B40 ----------
VALLEY_GRID = (41, 41, 13)                  # (delta, beta0, r) grid of the valley map


def save_valley(tag, surrogate, y_init, ystar, lower=LOWER, upper=UPPER):
    """Valley map from a final [MU] GP, no simulator calls: predicted physical MAE to y* on the full theta grid
    (latent mean, de-standardised with the frozen initial-design z-score, ddof 1). Writes data/<tag>_valley.npz."""
    y_init, ystar = np.asarray(y_init, float), np.asarray(ystar, float)
    centre, scale = y_init.mean(axis=0), np.maximum(y_init.std(axis=0, ddof=1), 1e-12)
    axes = [np.linspace(lo, hi, n) for lo, hi, n in zip(lower, upper, VALLEY_GRID)]
    grid = np.stack(np.meshgrid(*axes, indexing="ij"), axis=-1).reshape(-1, 3)
    mean = np.concatenate([surrogate.posterior_mean(torch.tensor(g, dtype=torch.float64).contiguous()).mean.detach().numpy()
                           for g in np.array_split(grid, 40)])
    mae = np.mean(np.abs(mean * scale + centre - ystar), axis=1).reshape(VALLEY_GRID)
    np.savez_compressed(DATA / f"{tag}_valley.npz", mae=mae, delta=axes[0], beta0=axes[1], r=axes[2])


def s4v():
    """Valley map of S3 (its GP was not saved): refit training version 24 on the 40 stored observations with [MU]'s own fit
    seed and settings. Check against the stored run: M7 residual/radius and GP prediction at theta_hat."""
    from mutaco.acquisition.confidence_geometry import evaluate_confidence_geometry, FixedBeta
    from mutaco.randomness import SeedCoordinate, SeedDeriver
    from mutaco.response.response_standardization import StandardizedTarget
    from mutaco.surrogate.exact_multitask_gp import GPFitConfig, SurrogateTrainingData, fit_exact_multitask_gp_with_recovery
    torch.set_num_threads(2)
    sim = Bridge23Simulator()
    res = json.load(open(DATA / "S3_results.json"))
    ystar = np.array(res["target_call"]["y"])
    intent = b40_intent(sim, res["target_call"]["y"])
    th, y, _ = read_obs("S3")
    centre, scale = y[:16].mean(axis=0), np.maximum(y[:16].std(axis=0, ddof=1), 1e-12)
    th = np.clip(th, LOWER, UPPER)                                    # CSV keeps 7 digits
    data = SurrogateTrainingData(torch.tensor(th).contiguous(), torch.tensor((y - centre) / scale).contiguous(),
                                 sim.capabilities.parameter_spec, tuple(f"S3-{i}" for i in range(len(th))), "S3-refit")
    cfg = GPFitConfig.from_seed_deriver(SeedDeriver(intent.identity(), intent.root_seed),
                                        SeedCoordinate("gp_fit", ("training_version", 24)), **dict(intent.gp_settings))
    fit = fit_exact_multitask_gp_with_recovery(data, config=cfg, warm_start_states=(), training_version=24)
    gp = fit.surrogate
    if gp is None:
        raise RuntimeError(f"S3 refit failed: {fit.diagnostic.failure_message}")
    geo = evaluate_confidence_geometry(gp.posterior(torch.tensor([THETA_STAR], dtype=torch.float64)),
                                       StandardizedTarget(torch.tensor((ystar - centre) / scale).contiguous(), tuple(sim.names), "S3-refit"),
                                       beta=FixedBeta(2.0))
    pred = gp.posterior_mean(torch.tensor([res["theta_hat"]], dtype=torch.float64)).mean.detach().numpy()[0] * scale + centre
    chk = {"residual_squared": [float(geo.residual_squared.item()), res["M7"]["residual_squared"]],
           "radius_squared": [float(geo.radius_squared.item()), res["M7"]["radius_squared"]],
           "max_abs_diff_prediction_at_theta_hat": float(np.max(np.abs(pred - np.array(res["predicted_response"]))))}
    save_valley("S3", gp, y[:16], ystar)
    save_json(DATA / "S3_valley_refit_check.json", chk)
    print("S3 refit vs stored run:", json.dumps(chk))


def b40_intent(sim, target, root_seed=ROOT_SEED):
    """[MU] B40 profile: 16 scrambled Sobol + 24 sequential, z-score transform, correlated multitask GP,
    compatibility-screened proposals, continuous posterior-mean physical MAE recommendation; float64, CPU."""
    from mutaco.identity.sequential_scientific_identity import SequentialScientificIntent
    caps = sim.capabilities
    return SequentialScientificIntent(
        simulator_identity=caps.simulator_identity,
        simulator_definition_metadata=caps.definition_metadata,
        parameter_spec=caps.parameter_spec, response_spec=caps.response_spec,
        physical_target=tuple(float(v) for v in target),
        initial_design_policy="scrambled_sobol", initial_point_count=16, caller_initial_points=None,
        sequential_rounds=24,
        transform_settings={"policy": "initial_design_zscore_v1", "ddof": 1, "scale_floor": 1e-12},
        gp_settings={"likelihood": "task_diagonal_gaussian",          # run 1 failed the absolute 1e-10 symmetry guard
                     "covariance_validation_policy": "structural_symmetric_materialization_v1"},  # (asym 2.9e-10, rel 6e-11)
        acquisition_settings={"raw_policy": "scrambled_sobol", "raw_samples": 64, "restarts": 4,
                              "max_iterations": 8, "learning_rate": 0.05, "alpha": 0.1, "tau_interior": 1e-8},
        recommendation_policy="continuous_posterior_mean_physical_l1_mae",
        duplicate_policy="best_ranked_unevaluated_raw_v1",   # run 2 stopped on an exact duplicate (round 4)
        dtype=torch.float64, root_seed=root_seed, seed_coordinate_schema={"stage": "23", "version": "1"})


def run_b40(theta_star, tag, k, root_seed=ROOT_SEED, target_call=None, lower=LOWER, upper=UPPER):
    """[MU] B40 on one hidden target; k = target number (seeds ROOT+1+10(k-1) target, +2 fresh). Writes <tag>_results.json,
    <tag>_observations.csv. T1 = S3 (tag "S3"); T2, T3 = MU3 part A (spec §H)."""
    from mutaco.sequential_search.sequential_runner import run_sequential, SequentialRunnerConfig
    from mutaco.acquisition.confidence_geometry import evaluate_confidence_geometry, FixedBeta
    torch.set_num_threads(2)
    sim = Bridge23Simulator(raw_dir=RAW / tag, lower=lower, upper=upper)         # own raw folder: parallel runs share call tags
    t0 = time.time()
    THETA_STAR = tuple(theta_star)                                               # local: this run's hidden target
    tgt = target_call or call(sim, THETA_STAR, "target", k - 1, ROOT_SEED + 1 + 10 * (k - 1))   # y* (spec F2 fix 5)
    intent = b40_intent(sim, tgt["y"], root_seed)

    def progress(ev):
        if "simulation" in str(ev.kind).lower() and "complet" in str(ev.kind).lower():
            print(f"  B40 obs {ev.logical_index} done ({time.time() - t0:.0f} s)", flush=True)
    res = run_sequential(sim, config=SequentialRunnerConfig(intent=intent, device=torch.device("cpu")),
                         progress_callback=progress)
    out = {"status": str(res.status), "failure": res.failure_explanation, "target_call": tgt, "theta_star": THETA_STAR,
           "sobol_seed": sobol_seed(intent),
           "intent": {"transform": dict(intent.transform_settings), "gp": dict(intent.gp_settings),
                      "acquisition": dict(intent.acquisition_settings), "recommendation": intent.recommendation_policy,
                      "initial": [intent.initial_design_policy, 16], "rounds": 24, "root_seed": root_seed,
                      "duplicate_policy": intent.duplicate_policy},
           "timings": res.timings, "physical_accounting": res.physical_accounting}
    obs = [(o.logical_index, o.phase.value) + tuple(o.theta.tolist()) + tuple(o.response_physical.tolist())
           for o in res.observations]
    write_rows(DATA / f"{tag}_observations.csv", f"{tag} MUTACO B40 observations (target theta* = {THETA_STAR})",
               ["index", "phase"] + list(NAMES) + sim.names, obs)
    if res.recommendation is not None:
        th_hat = tuple(float(x) for x in res.recommendation.selected_theta.tolist())
        out["theta_hat"] = th_hat
        out["predicted_response"] = res.recommendation.predicted_physical_response.tolist()
        out["rec_score_mae"] = float(res.recommendation.score)
        geo = evaluate_confidence_geometry(res.terminal_surrogate.posterior(torch.tensor([THETA_STAR], dtype=torch.float64)),
                                           res.standardized_target, beta=FixedBeta(2.0))
        out["M7"] = {"feasible": bool(geo.feasible.item()), "residual_squared": float(geo.residual_squared.item()),
                     "radius_squared": float(geo.radius_squared.item()), "margin": float(geo.margin.item())}
        geo_hat = evaluate_confidence_geometry(res.terminal_surrogate.posterior(torch.tensor([th_hat], dtype=torch.float64)),
                                               res.standardized_target, beta=FixedBeta(2.0))
        out["compat_theta_hat"] = {"feasible": bool(geo_hat.feasible.item()), "margin": float(geo_hat.margin.item())}
        pm = res.terminal_surrogate.posterior_mean(torch.tensor([THETA_STAR], dtype=torch.float64))
        out["posterior_std_target_at_theta_star"] = pm.mean.tolist()
        save_valley(tag, res.terminal_surrogate, [o.response_physical.tolist() for o in res.observations[:16]], tgt["y"], lower, upper)
        fresh = call(sim, th_hat, "assessment", k - 1, ROOT_SEED + 2 + 10 * (k - 1))   # M5
        out["fresh_call"] = fresh
    save_json(DATA / f"{tag}_results.json", out)
    print(f"{tag}: status {res.status}; theta_hat {out.get('theta_hat')}; M7 {out.get('M7', {}).get('feasible')}; "
          f"{time.time() - t0:.0f} s wall")


def s3():
    run_b40(THETA_STAR, "S3", 1)


# ---------------------------------------------------------------- S4: MU3 benchmark (spec §H) ----------
TARGETS = {1: THETA_STAR, 2: (1.2, 0.315, 0.8), 3: (0.65, 0.26, 0.9)}     # T1 reuses S3
RUNS = {1: (1, ROOT_SEED, "S3"), 2: (2, ROOT_SEED, "MU3_T2"), 3: (3, ROOT_SEED, "MU3_T3"),   # run id: (target, root seed, MUTACO tag)
        4: (1, ROOT_SEED + 1, "MU3_T1r1"), 5: (1, ROOT_SEED + 2, "MU3_T1r2")}
RUN_TAG = {r: v[2] for r, v in RUNS.items()}
BASE_TAG = {1: "MU3_T1", 2: "MU3_T2", 3: "MU3_T3", 4: "MU3_T1r1", 5: "MU3_T1r2"}      # prefix of baseline files


def sobol_seed(intent):
    """Seed of [MU]'s initial scrambled-Sobol design for this intent (runner: coordinate initial_design/initial/0)."""
    from mutaco.randomness import SeedCoordinate, SeedDeriver
    return int(SeedDeriver(intent.identity(), intent.root_seed).seed_for(SeedCoordinate("initial_design", ("initial", 0))))


def sobol_points(seed, n):
    """Same engine as [MU] design.initial_design: torch SobolEngine(3, scramble, seed), mapped to the box."""
    u = torch.quasirandom.SobolEngine(3, scramble=True, seed=seed).draw(n, dtype=torch.float64)
    lo, hi = torch.tensor(LOWER, dtype=torch.float64), torch.tensor(UPPER, dtype=torch.float64)
    return (lo + u * (hi - lo)).numpy()


def read_obs(tag):
    """(theta [n,3], y [n,20], phase list) from <tag>_observations.csv."""
    import numpy as np
    rows = [l.split(",") for l in (DATA / f"{tag}_observations.csv").read_text().splitlines() if l and not l.startswith("#")][1:]
    return (np.array([[float(v) for v in r[2:5]] for r in rows]), np.array([[float(v) for v in r[5:]] for r in rows]),
            [r[1] for r in rows])


def best_observed(theta, y, ystar):
    """[MU] recommend_best_observed_physical_mae rule: earliest row minimising mean_m |y_m - y*_m|."""
    import numpy as np
    mae = np.mean(np.abs(y - ystar), axis=1)
    return int(np.argmin(mae)), mae


def s4a():
    for k in (2, 3):
        if (DATA / f"{RUN_TAG[k]}_results.json").exists():
            continue                                                             # resume: run already finished
        run_b40(TARGETS[k], RUN_TAG[k], k)


def bo_propose(theta, mae, rnd, k):
    """Scalar BO step: SingleTaskGP (BoTorch defaults: Matern-5/2 ARD, inferred noise, input normalised to the unit cube,
    outcome standardised) on -MAE; qLogNEI, q = 1, raw 64, restarts 4 ([MU]'s acquisition budget)."""
    from botorch.models import SingleTaskGP
    from botorch.models.transforms import Standardize
    from botorch.fit import fit_gpytorch_mll
    from botorch.acquisition.logei import qLogNoisyExpectedImprovement
    from botorch.optim import optimize_acqf
    from gpytorch.mlls import ExactMarginalLogLikelihood
    lo, hi = torch.tensor(LOWER, dtype=torch.float64), torch.tensor(UPPER, dtype=torch.float64)
    X = (torch.tensor(theta, dtype=torch.float64) - lo) / (hi - lo)
    Y = -torch.tensor(mae, dtype=torch.float64).unsqueeze(-1)
    torch.manual_seed(ROOT_SEED + 100 * k + rnd)
    gp = SingleTaskGP(X, Y, outcome_transform=Standardize(m=1))
    fit_gpytorch_mll(ExactMarginalLogLikelihood(gp.likelihood, gp))
    acq = qLogNoisyExpectedImprovement(gp, X_baseline=X, prune_baseline=True)
    bounds = torch.stack([torch.zeros(3), torch.ones(3)]).to(torch.float64)
    cand, _ = optimize_acqf(acq, bounds=bounds, q=1, num_restarts=4, raw_samples=64)
    return (lo + cand[0] * (hi - lo)).numpy()


def s4c():
    """MU3 part C (repeatability): MUTACO on T1 with root seeds 2300001, 2300002 (same y*), then Sobol + BO for those runs."""
    y1 = json.load(open(DATA / "S3_results.json"))["target_call"]
    for r in (4, 5):
        if not (DATA / f"{RUN_TAG[r]}_results.json").exists():
            run_b40(TARGETS[1], RUN_TAG[r], 1, root_seed=RUNS[r][1], target_call=y1)
    for r in (4, 5):
        s4b(r)


def s4r(rid):
    """One whole MU3 run (id 1-5): MUTACO (skipped if stored; T1 repeats reuse the S3 target call), then Sobol and BO.
    Runs are independent, so two can run side by side (MU23_WORKERS=7 each)."""
    k, root, tag = RUNS[rid]
    if not (DATA / f"{tag}_results.json").exists():
        y1 = json.load(open(DATA / "S3_results.json"))["target_call"] if k == 1 else None
        run_b40(TARGETS[k], tag, k, root_seed=root, target_call=y1)
    s4b(rid)


def abc_rejection(theta, y, ystar, keep=10):
    """Rejection ABC (spec §H ext.): distance = physical MAE; keep the `keep` nearest; Epanechnikov weights, bandwidth =
    keep-th distance (the farthest kept point gets weight 0, so h is nudged by 1e-12 relative). Returns mean, std, weights."""
    import numpy as np
    dist = np.mean(np.abs(y - ystar), axis=1)
    idx = np.argsort(dist, kind="stable")[:keep]
    h = dist[idx[-1]] * (1 + 1e-12)
    w = 1 - (dist[idx] / h) ** 2
    w = w / w.sum()
    mean = w @ theta[idx]
    std = np.sqrt(w @ (theta[idx] - mean) ** 2)
    return mean, std, idx, w


def s4d():
    """ABC on the 40 Sobol simulations of every run (no new simulations except the fresh check at theta_hat)."""
    import numpy as np
    sim = Bridge23Simulator()
    for r in RUNS:
        tag = f"{BASE_TAG[r]}_abc"
        src = DATA / f"{BASE_TAG[r]}_sobol_results.json"
        if (DATA / f"{tag}_results.json").exists() or not src.exists():
            continue
        sob = json.load(open(src)); k = RUNS[r][0]
        th, y, ph = read_obs(f"{BASE_TAG[r]}_sobol")
        ystar = np.array(sob["target_call"]["y"])
        mean, std, idx, w = abc_rejection(th, y, ystar)
        fresh = call(sim, tuple(float(v) for v in mean), f"{tag}_assessment", 0, ROOT_SEED + 10_000 * r + 5002)
        save_json(DATA / f"{tag}_results.json", {"method": "abc", "target": k, "theta_star": TARGETS[k],
                  "root_seed": RUNS[r][1], "theta_hat": mean.tolist(), "posterior_std": std.tolist(),
                  "accepted_index": idx.tolist(), "weights": w.tolist(), "target_call": sob["target_call"], "fresh_call": fresh})
        write_rows(DATA / f"{tag}_observations.csv", f"{tag}: same 40 Sobol simulations as {BASE_TAG[r]}_sobol",
                   ["index", "phase"] + list(NAMES) + sim.names,
                   [[j, ph[j]] + list(map(float, th[j])) + list(map(float, y[j])) for j in range(len(ph))])
        print(f"{tag}: theta_hat {np.round(mean, 4).tolist()} +- {np.round(std, 4).tolist()}", flush=True)


def npe_fit(theta, y, ystar, seed, n_samples=10_000):
    """Neural posterior estimation with sbi defaults (spec §H): uniform prior on the domain, x = 20-vector; returns posterior samples."""
    from sbi.inference import NPE
    from sbi.utils import BoxUniform
    torch.manual_seed(seed)
    lo, hi = torch.tensor(LOWER, dtype=torch.float32), torch.tensor(UPPER, dtype=torch.float32)
    prior = BoxUniform(lo, hi)
    inf = NPE(prior=prior, show_progress_bars=False)
    inf.append_simulations(torch.tensor(theta, dtype=torch.float32), torch.tensor(y, dtype=torch.float32))
    inf.train()
    post = inf.build_posterior()
    s = post.sample((n_samples,), x=torch.tensor(ystar, dtype=torch.float32), show_progress_bars=False)
    return s.numpy().astype(float)


def s4n(rid=None):
    """NPE on the 40 Sobol simulations of each run; the only simulator call is the fresh check at theta_hat."""
    torch.set_num_threads(2)
    sim = Bridge23Simulator()
    for r in ([rid] if rid else RUNS):
        tag = f"{BASE_TAG[r]}_npe"
        src = DATA / f"{BASE_TAG[r]}_sobol_results.json"
        if (DATA / f"{tag}_results.json").exists() or not src.exists():
            continue
        sob = json.load(open(src)); k = RUNS[r][0]
        th, y, ph = read_obs(f"{BASE_TAG[r]}_sobol")
        ystar = np.array(sob["target_call"]["y"])
        fits = [npe_fit(th, y, ystar, ROOT_SEED + 10_000 * r + 6000 + j) for j in range(5)]   # j = 0: the method; 1-4: training spread
        mean, std = fits[0].mean(axis=0), fits[0].std(axis=0, ddof=1)
        fresh = call(sim, tuple(float(v) for v in mean), f"{tag}_assessment", 0, ROOT_SEED + 10_000 * r + 5003)
        save_json(DATA / f"{tag}_results.json", {"method": "npe", "target": k, "theta_star": TARGETS[k],
                  "root_seed": RUNS[r][1], "theta_hat": mean.tolist(), "posterior_std": std.tolist(),
                  "theta_hat_5_training_seeds": [f.mean(axis=0).tolist() for f in fits],
                  "posterior_std_5_training_seeds": [f.std(axis=0, ddof=1).tolist() for f in fits],
                  "target_call": sob["target_call"], "fresh_call": fresh})
        write_rows(DATA / f"{tag}_observations.csv", f"{tag}: same 40 Sobol simulations as {BASE_TAG[r]}_sobol",
                   ["index", "phase"] + list(NAMES) + sim.names,
                   [[j, ph[j]] + list(map(float, th[j])) + list(map(float, y[j])) for j in range(len(ph))])
        print(f"{tag}: theta_hat {np.round(mean, 4).tolist()} +- {np.round(std, 4).tolist()}", flush=True)


def s4b(only=None):
    """MU3 part B: Sobol-40 and scalar BO for each run id; first 16 points and responses taken from that run's MUTACO run."""
    import numpy as np
    torch.set_num_threads(2)
    sim = Bridge23Simulator()
    for rid in ([only] if only else (1, 2, 3)):
        k = RUNS[rid][0]
        mu = json.load(open(DATA / f"{RUN_TAG[rid]}_results.json"))
        ystar = np.array(mu["target_call"]["y"])
        th0, y0, ph = read_obs(RUN_TAG[rid])
        th_init, y_init = th0[:16], y0[:16]
        assert all(p == "initial" for p in ph[:16])
        for method in ("sobol", "bo"):
            t0 = time.time()
            tag = f"{BASE_TAG[rid]}_{method}"
            if (DATA / f"{tag}_results.json").exists():
                continue                                                         # resume: run already finished
            sob = sobol_points(mu.get("sobol_seed") or sobol_seed(b40_intent(sim, mu["target_call"]["y"], RUNS[rid][1])), 40)
            assert np.allclose(sob[:16], th_init, rtol=0, atol=1e-5), "Sobol seed does not reproduce the initial design (CSV has 7 digits)"
            theta, y = [*sob[:16]], [*y_init]                                  # exact design points; CSV keeps 7 digits
            for rnd in range(24):
                i = 16 + rnd
                th = sob[i] if method == "sobol" else bo_propose(np.array(theta), np.mean(np.abs(np.array(y) - ystar), 1), rnd, rid)
                seed = ROOT_SEED + 10_000 * rid + (0 if method == "sobol" else 1000) + i
                rec = call(sim, tuple(float(x) for x in th), tag, i, seed)
                theta.append(np.array(rec["theta"])); y.append(np.array(rec["y"]))
                print(f"  {tag} obs {i + 1}/40 ({time.time() - t0:.0f} s)", flush=True)
            theta, y = np.array(theta), np.array(y)
            ib, mae = best_observed(theta, y, ystar)
            fresh = call(sim, tuple(theta[ib]), f"{tag}_assessment", 0, ROOT_SEED + 10_000 * rid + 5000 + (0 if method == "sobol" else 1))
            write_rows(DATA / f"{tag}_observations.csv", f"{tag} observations (target T{k} = {TARGETS[k]}; rows 0-15 from {RUN_TAG[rid]})",
                       ["index", "phase"] + list(NAMES) + sim.names,
                       [[j, "initial" if j < 16 else method] + list(map(float, theta[j])) + list(map(float, y[j])) for j in range(40)])
            save_json(DATA / f"{tag}_results.json", {"method": method, "target": k, "theta_star": TARGETS[k], "root_seed": RUNS[rid][1],
                      "theta_hat": [float(v) for v in theta[ib]], "best_index": ib, "best_observed_mae": float(mae[ib]),
                      "target_call": mu["target_call"], "fresh_call": fresh, "wall_s": time.time() - t0})
            print(f"{tag}: theta_hat {np.round(theta[ib], 4).tolist()} ({time.time() - t0:.0f} s)", flush=True)


# ---------------------------------------------------------------- S5: slow-bond observability (spec §I) ----------
R_SCAN = (0.10, 0.15, 0.20, 0.25, 0.30, 0.40, 0.55, 0.70, 0.85, 1.00)
R_STEP = 0.03                               # half-width of the central difference in r
WIDE_LOWER = (0.6, 0.22, 0.1)               # wide domain: r in [0.1, 1]
WIDE = {1: ("MU6_W1", (0.8, 0.29, 0.2), 4), 2: ("MU6_W2", THETA_STAR, 5)}   # run: (tag, hidden target, seed index k of run_b40)


def s5a():
    """r-scan: 20-vector at r and r +- h, delta and beta0 of T1; writes S5_rscan.csv (J1, J2: mean over seeds, seed sem)."""
    sim = Bridge23Simulator(raw_dir=RAW / "S5")
    rows, t0 = [], time.time()
    for i, (r, sgn) in enumerate((r, s) for r in R_SCAN for s in (0, 1, -1)):
        rec = call(sim, THETA_STAR[:2] + (r + sgn * R_STEP,), "S5", i, ROOT_SEED + 70_000 + i)
        J = np.array(rec["J"])
        rows.append([i, r, sgn, *J.mean(axis=0).tolist(), *(J.std(axis=0, ddof=1) / math.sqrt(len(J))).tolist(), rec["wall_s"]] + rec["y"] + rec["sem"])
    write_rows(DATA / "S5_rscan.csv", f"S5 r-scan at delta, beta0 = {THETA_STAR[:2]}, rows at r + sign*{R_STEP} (spec §I)",
               ["call", "r", "sign", "J1", "J2", "J1_sem", "J2_sem", "wall_s"] + sim.names + ["sem_" + n for n in sim.names], rows)
    print(f"S5a: {len(rows)} calls, {time.time() - t0:.0f} s wall")


def s5b(w):
    """MUTACO B40 on the wide r domain; W2 reuses the stored S3 target call (same theta*)."""
    tag, theta, k = WIDE[w]
    tgt = json.load(open(DATA / "S3_results.json"))["target_call"] if w == 2 else None
    run_b40(theta, tag, k, target_call=tgt, lower=WIDE_LOWER)


if __name__ == "__main__":
    {"s1": s1, "s2": s2, "s3": s3, "s4a": s4a, "s4b": s4b, "s4c": s4c, "s4d": s4d, "s4v": s4v, "s4r": s4r, "s4n": s4n, "s5a": s5a, "s5b": s5b}[sys.argv[1]](*sys.argv[2:3] and [int(sys.argv[2].lstrip("w"))])
