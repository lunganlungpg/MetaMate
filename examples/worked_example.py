"""
MetaMate worked example -- the "mathematical novelty test" from the proposal.

8 parents, 3 environments, 24 plots, at most 12 distinct crosses.
Environment 3 is a farm whose residual variance is uncertain (1 to 6),
and the genetic correlation between environments is uncertain (0.1 to 0.9).

Run from the repository root:
    python examples/worked_example.py
It writes figures/ (PNG + SVG), tables/ (CSV + Markdown) and docs/results.html.
"""
import json
import sys
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "python"))

import metamate as mm                      # noqa: E402
from metamate import plots                 # noqa: E402

FIG, TAB, DOCS = ROOT / "figures", ROOT / "tables", ROOT / "docs"
for d in (FIG, TAB, DOCS):
    d.mkdir(exist_ok=True)

# ------------------------------------------------------------------ setup
p, F = 8, 3
ENV = ["Farm A", "Farm B", "Farm C"]

# Uncertainty set Theta: box vertices
scenarios = mm.scenario_grid(
    sigma2_e_ranges=[(0.5, 1.0), (0.5, 1.0), (1.0, 6.0)],
    rho_E=(0.1, 0.9),
    sigma2_s=(0.5,),
)
naive = mm.Scenario((1.0, 1.0, 1.0), rho_E=0.5, sigma2_g=1.0, sigma2_s=0.5)
pessimistic = mm.Scenario((1.0, 1.0, 6.0), rho_E=0.5, sigma2_g=1.0, sigma2_s=0.5)

cons = mm.Constraints(
    n_plots=24, max_crosses=12, env_capacity=(10, 10, 10), min_use=4, max_use=8
)

# ------------------------------------------------------------------ designs
# Baselines. "Kempthorne-Curnow" is the textbook partial diallel and the fair reference.
naive_circ = mm.spread_over_envs(mm.circulant_partial_diallel(p, 3), F, 2)
pd = mm.spread_over_envs(mm.kempthorne_curnow(p, 3), F, 2)
print("Kempthorne-Curnow estimable:", mm.estimability(pd, p, F)["estimable"])

# Decomposition: keep the KC crosses, only optimise WHERE they are planted.
kc_set = {tuple(c) for c in pd[:, :2]}
cons_alloc = mm.Constraints(n_plots=24, max_crosses=12, env_capacity=(10, 10, 10), min_use=4, max_use=8,
                            forbidden={tuple(c) for c in mm.candidate_crosses(p) if tuple(c) not in kc_set})
d_alloc, _, _ = mm.exchange_optimise(
    p, F, cons_alloc, mm.RobustObjective(p, F, scenarios), n_starts=3, seed=2, start=pd)

d_naive, _, tr_naive = mm.exchange_optimise(
    p, F, cons, mm.NominalObjective(p, F, naive), n_starts=8, seed=3, start=pd)
d_pess, _, _ = mm.exchange_optimise(
    p, F, cons, mm.NominalObjective(p, F, pessimistic), n_starts=8, seed=3, start=pd)
d_rob, _, tr_rob = mm.exchange_optimise(
    p, F, cons, mm.RobustObjective(p, F, scenarios), n_starts=10, seed=5,
    start=[d_naive, d_pess, pd])

designs = {
    "Simple circulant PD": naive_circ,
    "Kempthorne-Curnow PD": pd,
    "KC crosses, robust allocation": d_alloc,
    "Nominal A-optimal": d_naive,
    "Pessimistic A-optimal": d_pess,
    "RIMate robust": d_rob,
}

# ------------------------------------------------------------------ evaluation
rows, per_scen = [], {}
for name, d in designs.items():
    worst, k, vals = mm.robust_phi(d, p, F, scenarios)
    per_scen[name] = vals
    rows.append(dict(
        design=name,
        crosses=len(mm.distinct_crosses(d)),
        plots=len(d),
        plots_per_env="/".join(map(str, np.bincount(d[:, 2], minlength=F))),
        phi_naive=mm.phi(d, p, F, naive),
        phi_mean=float(vals.mean()),
        phi_worst=worst,
        worst_scenario=scenarios[k].label(),
    ))
base = rows[1]["phi_worst"]           # Kempthorne-Curnow partial diallel
for r in rows:
    r["gain_vs_KC_%"] = 100 * (base - r["phi_worst"]) / base

# optimiser stability: robust search from purely random starts, several seeds
stab = []
for sd in range(6):
    _, v, _ = mm.exchange_optimise(p, F, cons, mm.RobustObjective(p, F, scenarios), n_starts=2, seed=100 + sd)
    stab.append(dict(seed=100 + sd, worst_phi=v))
rand = [mm.robust_phi(mm.random_feasible(p, F, cons, np.random.default_rng(s)), p, F, scenarios)[0]
        for s in range(200)]
stab.append(dict(seed="200 random feasible designs (median)", worst_phi=float(np.median(rand))))
stab.append(dict(seed="200 random feasible designs (best)", worst_phi=float(np.min(rand))))

# robustness to lost plots
rng = np.random.default_rng(11)
loss = {}
for name, d in designs.items():
    loss[name] = {}
    for frac in (0.1, 0.2):
        vals, bad = [], 0
        for _ in range(200):
            dd = mm.drop_plots(d, frac, rng)
            if (np.bincount(dd[:, 2], minlength=F) == 0).any():
                bad += 1
                continue
            if not mm.estimability(dd, p, F)["estimable"]:
                bad += 1
            vals.append(mm.robust_phi(dd, p, F, scenarios)[0])
        loss[name][frac] = (np.array(vals), bad / 200)

# Monte-Carlo check of the analytic criterion
worst_theta = mm.Scenario((1.0, 1.0, 6.0), 0.9, 1.0, 0.5)
mc = []
for name, d in designs.items():
    analytic = np.sqrt(mm.phi(d, p, F, worst_theta))
    sim = mm.simulate_rmse(d, p, F, worst_theta, n_sim=2000)
    mc.append(dict(design=name, analytic_rmse=analytic, simulated_rmse=sim))

# ------------------------------------------------------------------ tables
import csv  # noqa: E402


def write_table(name, recs, fmt="{:.4f}"):
    keys = list(recs[0].keys())
    with open(TAB / f"{name}.csv", "w", newline="") as fh:
        w = csv.DictWriter(fh, keys)
        w.writeheader()
        w.writerows(recs)
    lines = ["| " + " | ".join(keys) + " |", "|" + "---|" * len(keys)]
    for r in recs:
        lines.append("| " + " | ".join(
            fmt.format(v) if isinstance(v, float) else str(v) for v in r.values()) + " |")
    (TAB / f"{name}.md").write_text("\n".join(lines) + "\n")


write_table("design_comparison", rows)
write_table("monte_carlo_check", mc)
write_table("optimiser_stability", stab)
write_table("scenario_values", [
    dict(scenario=s.label(), **{n: float(v[i]) for n, v in per_scen.items()})
    for i, s in enumerate(scenarios)])
write_table("robust_design_plots", [
    dict(parent_i=int(i) + 1, parent_j=int(j) + 1, environment=ENV[f]) for i, j, f in d_rob])
write_table("plot_loss", [
    dict(design=n, lost="%d%%" % (100 * f), mean_worst_phi=float(v[0].mean()),
         p_not_estimable=float(v[1])) for n, dct in loss.items() for f, v in dct.items()])

# ------------------------------------------------------------------ figures
plots.fig_concept(FIG / "fig1_concept")
plots.fig_estimability(FIG / "fig2_estimability")
plots.fig_designs({k: designs[k] for k in ("Kempthorne-Curnow PD", "Nominal A-optimal", "RIMate robust")},
                  p, F, ENV, FIG / "fig3_designs")
plots.fig_scenarios(scenarios, {k: per_scen[k] for k in ("Kempthorne-Curnow PD", "Nominal A-optimal", "RIMate robust")},
                    FIG / "fig4_scenarios")
plots.fig_contrast_heatmap(mm.pev_gcabar(d_rob, p, F, worst_theta),
                           mm.pev_gcabar(pd, p, F, worst_theta), FIG / "fig5_contrast_pev")
for name, d in designs.items():
    slug = {"Simple circulant PD": "simple_circulant", "Kempthorne-Curnow PD": "kempthorne_curnow",
            "KC crosses, robust allocation": "kc_reallocated", "Nominal A-optimal": "nominal_a_optimal",
            "Pessimistic A-optimal": "pessimistic_a_optimal", "RIMate robust": "robust"}[name]
    mm.write_plan(d, TAB / f"plan_{slug}.csv", ENV)
plots.fig_plot_loss({k: loss[k] for k in ("Kempthorne-Curnow PD", "Nominal A-optimal", "RIMate robust")},
                    FIG / "fig6_plot_loss")
plots.fig_convergence(tr_rob, FIG / "fig7_convergence")
plots.fig_spectrum({k: designs[k] for k in ("Kempthorne-Curnow PD", "Nominal A-optimal", "RIMate robust")},
                   p, FIG / "fig8_spectrum")

# ------------------------------------------------------------------ interactive report
keep = ["Kempthorne-Curnow PD", "KC crosses, robust allocation", "Nominal A-optimal", "RIMate robust"]
plots.interactive_report({k: designs[k] for k in keep}, scenarios, {k: per_scen[k] for k in keep},
                         [r for r in rows if r["design"] in keep], p, F, ENV, DOCS / "results.html")

(DOCS / "worked_example.json").write_text(json.dumps({
    "p": p, "F": F, "env": ENV,
    "designs": {k: v.tolist() for k, v in designs.items()},
    "summary": rows,
}, indent=1))

print(open(TAB / "design_comparison.md").read())
print(open(TAB / "monte_carlo_check.md").read())
print(open(TAB / "plot_loss.md").read())
print(open(TAB / "optimiser_stability.md").read())
