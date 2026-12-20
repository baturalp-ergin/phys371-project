"""cond26.py - stage 26 test I8: MUTACO with 4 chosen vs 4 evenly spaced measurement conditions (exact N = 5, 1 % noise).
Usage: python cond26.py K DESIGN   (K = target 0..7, DESIGN = greedy | even). Writes data/I8_<design>_t<K>.json. The MUTACO loop is unchanged."""
import os
for _v in ("OMP_NUM_THREADS", "MKL_NUM_THREADS", "OPENBLAS_NUM_THREADS"):
    os.environ.setdefault(_v, "1")
import sys, json, time, importlib.util
from pathlib import Path
import numpy as np
import torch

HERE = Path(__file__).resolve().parent
DATA = HERE / "data"
spec = importlib.util.spec_from_file_location("mutaco25_s25", HERE.parent / "25) Two Species MUTACO Hysteresis" / "mutaco25.py")
m25 = importlib.util.module_from_spec(spec); sys.modules["mutaco25_s25"] = m25; spec.loader.exec_module(m25)
m23 = m25.m23
DESIGNS = {"greedy": [(0.03, 6), (0.1, 30), (0.03, 8), (0.1, 40)],      # I4 greedy D-optimal choice
           "even": [(0.1, 2), (0.1, 6), (0.1, 14), (0.1, 40)]}


class CondSim(m25.ExactAreaSimulator):
    """Exact area simulator with a chosen list of (dbeta, tau/N) conditions as the response."""

    def __init__(self, conds, noise):
        super().__init__(noise=noise)
        self.points = list(conds)
        self.names = [f"A1_db{db:g}_tauN{x:g}" for db, x in self.points]
        self._caps = m25.make_caps(self.NAMES, self.LOWER, self.UPPER, "phys371-stage26-cond-%d" % len(conds), False,
                                   {"N": self.N, "conds": [list(c) for c in conds], "driver": "cond26.py"}, self.names)


def main(k, design, noise=0.01):
    path = DATA / f"I8_{design}_t{k}.json"
    if path.exists():
        return
    sim = CondSim(DESIGNS[design], noise)
    lo, hi = np.array(sim.LOWER), np.array(sim.UPPER)
    u = torch.quasirandom.SobolEngine(2, scramble=True, seed=m25.ROOT).draw(30, dtype=torch.float64).numpy()[k]
    tstar = lo + (0.1 + 0.8 * u) * (hi - lo)                       # same theta* as stage-25 P1 target k
    ystar = sim.observe(tstar, m25.ROOT + k)
    hold_star = sim.held_out(tstar)
    seed = m25.ROOT + 7000 + 1000 * (k + 1)
    t0 = time.time()
    res, intent = m25.mutaco_run(sim, ystar, seed)
    P40 = m25.sobol_pts(m23.sobol_seed(intent), 40, sim.LOWER, sim.UPPER)
    Y40 = np.array([sim.observe(p, seed) for p in P40])
    i, _ = m25.best_obs(P40, Y40, ystar)
    cands = {"sobol40": P40[i]}
    if res.recommendation is not None:
        cands["mutaco"] = np.array(res.recommendation.selected_theta.tolist())
    out = {"target": k, "design": design, "theta_star": tstar.tolist(), "status": str(res.status), "n_obs": len(res.observations),
           "failure": res.failure_explanation, "methods": {}}
    for name, tb in cands.items():
        hb = np.array(sim.held_out(tb)); h0 = np.array(hold_star)
        out["methods"][name] = {"theta_hat": tb.tolist(), "e_theta": float(np.max(np.abs(tb - tstar) / (hi - lo))),
                                "e_A": float(np.sqrt(np.mean((hb - h0) ** 2) / np.mean(h0 ** 2)))}
    out["wall_s"] = time.time() - t0
    json.dump(out, open(path, "w"), indent=1)
    print(f"I8 {design} t{k}: {out['status']} {({n: round(m['e_theta'], 4) for n, m in out['methods'].items()})} {out['wall_s']:.0f} s", flush=True)


if __name__ == "__main__":
    main(int(sys.argv[1]), sys.argv[2])
