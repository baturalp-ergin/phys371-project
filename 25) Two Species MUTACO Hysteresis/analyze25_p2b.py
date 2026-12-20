"""Stage 25 addendum A7: test table for the second KMC target T3 (rules fixed in HYST_MUTACO.md A7). Writes data/P2b_report.md."""
import json
import math
from pathlib import Path
DATA = Path(__file__).resolve().parent / "data"
res = {}
for w in ("mutaco", "base"):
    p = DATA / f"P2b_t2_{w}.json"
    if p.exists():
        d = json.load(open(p))
        res[w] = d
rows = ["| method | status | d_delta/range | d_beta0/range | d_r/range (report) | fresh MAE +- err | e_A +- err | recovered (<=0.1, <=0.1, e_A<=0.10) |", "|---|---|---|---|---|---|---|---|"]
meth = {}
for w, d in res.items():
    for n, m in d["methods"].items():
        meth[n] = m
        dd = m["dtheta_range"]
        ok = abs(dd[0]) <= 0.1 and abs(dd[1]) <= 0.1 and m["e_A"] <= 0.10
        rows.append(f"| {n} | {d.get('mutaco_status', 'done')} | {dd[0]:+.3f} | {dd[1]:+.3f} | {dd[2]:+.3f} | {m['fresh_mae']:.2e} +- {m['fresh_mae_err']:.1e} | {m['e_A']:.3f} +- {m['e_A_err']:.3f} | {'pass' if ok else 'FAIL'} |")
for w, d in res.items():
    if "sobol40" in d:
        rows.append(f"| sobol40 | {d['sobol40']} | - | - | - | - | - | not run |")
    if w == "mutaco" and "mutaco" not in d["methods"]:
        rows.append(f"| mutaco | {d['mutaco_status']} {d['mutaco_failure']} | - | - | - | - | - | FAIL (no theta_hat) |")
rows.append("")
if "mutaco" in meth:
    for b in ("bo", "sobol40"):
        if b in meth:
            m, o = meth["mutaco"], meth[b]
            diff = o["fresh_mae"] - m["fresh_mae"]; sig = math.hypot(m["fresh_mae_err"], o["fresh_mae_err"])
            verdict = "MUTACO better" if diff > 2 * sig else ("baseline better" if -diff > 2 * sig else "no difference shown")
            rows.append(f"- MUTACO vs {b}: fresh MAE difference (baseline - MUTACO) = {diff:.2e} +- {sig:.1e} ({diff / sig:+.1f} sigma): **{verdict}** (A7 rule: > 2 sigma).")
(DATA / "P2b_report.md").write_text("\n".join(rows) + "\n")
print("\n".join(rows))
