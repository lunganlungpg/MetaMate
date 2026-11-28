"""
Case study: what happens when the variances are UNKNOWN and must be estimated (REML)?

Every Phi in the worked example assumes the variance parameters are known. Here each
design from the worked example is used to simulate trials. Each simulated trial is
analysed the way a breeder would: estimate the variances by REML from the trial
itself, then predict GCA with those estimates.

Two "true worlds" (Farm C noisy with strong G x E correlation; all farms equal) and
two analysis models (full heterogeneous model; one shared residual variance).

Run from the repository root (about 8 minutes):
    python examples/unknown_variance.py
Writes tables/unknown_variance.{csv,md} and figures/fig9_unknown_variance.{png,svg}.
"""
import csv
import json
import sys
import time
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "python"))

import metamate as mm                      # noqa: E402
from metamate import plots, reml           # noqa: E402

p, F = 8, 3
N_SIM = 200
J = json.loads((ROOT / "docs" / "worked_example.json").read_text())
names = ["Kempthorne-Curnow PD", "KC crosses, robust allocation", "Nominal A-optimal", "RIMate robust"]
designs = {k: np.array(J["designs"][k]) for k in names}

truths = {
    "Farm C noisy (σ²=1/1/6, ρ=0.9)": mm.Scenario((1.0, 1.0, 6.0), 0.9, 1.0, 0.5),
    "Farms equal (σ²=1/1/1, ρ=0.5)": mm.Scenario((1.0, 1.0, 1.0), 0.5, 1.0, 0.5),
}
models = {"full": "REML, separate σ² per farm", "homogeneous": "REML, one shared σ²"}

rows, t0 = [], time.time()
for tname, truth in truths.items():
    for dname, d in designs.items():
        for mkey, mlabel in models.items():
            r = reml.simulate_unknown_variance(d, p, F, truth, model=mkey, n_sim=N_SIM, seed=11)
            est = r["est"]
            rows.append(dict(
                truth=tname, design=dname, analysis=mlabel,
                rmse_known=r["rmse_known"], rmse_reml=r["rmse_reml"],
                inflation_pct=r["inflation_%"],
                coverage_known=r["coverage_known"], coverage_reml=r["coverage_reml"],
                boundary_pct=r["boundary_%"],
                median_sigma2_s=float(np.median(est[:, 2])),
                median_rho=float(np.median(est[:, 1])),
            ))
            print(f"{time.time() - t0:5.0f}s  {tname[:12]:12s} {dname[:22]:22s} {mkey:11s} "
                  f"known {r['rmse_known']:.3f}  reml {r['rmse_reml']:.3f}  "
                  f"cov {r['coverage_reml']:.2f}  boundary {r['boundary_%']:.0f}%", flush=True)

TAB = ROOT / "tables"
keys = list(rows[0])
with open(TAB / "unknown_variance.csv", "w", newline="") as fh:
    w = csv.DictWriter(fh, keys)
    w.writeheader()
    w.writerows(rows)
lines = ["| " + " | ".join(keys) + " |", "|" + "---|" * len(keys)]
for r in rows:
    lines.append("| " + " | ".join(f"{v:.3f}" if isinstance(v, float) else str(v) for v in r.values()) + " |")
(TAB / "unknown_variance.md").write_text("\n".join(lines) + "\n")

plots.fig_unknown_variance(rows, list(truths), names, list(models.values()),
                           ROOT / "figures" / "fig9_unknown_variance")
print((TAB / "unknown_variance.md").read_text())
