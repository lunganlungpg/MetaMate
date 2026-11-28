# MetaMate

**Robust, estimand-first sparse mating designs for plant breeding.**

Most mating designs pick a crossing structure first and estimate genetic effects afterwards.
MetaMate starts from the other end. You state which genetic comparisons you need, and MetaMate
finds the crossing plan that measures them most precisely. The plan stays good even when you
are unsure how noisy each farm is or how strongly genotypes interact with environments.

![Traditional vs MetaMate pipeline](figures/fig1_concept.png)

---

## Start here (60 seconds, nothing to install)

| I want to… | Open |
|---|---|
| **Play with designs by clicking.** Build crosses and watch estimability and precision update live. | [`docs/index.html`](docs/index.html) (download it and double-click, or enable GitHub Pages; see below) |
| See the results of the worked example as interactive charts | [`docs/results.html`](docs/results.html) |
| Learn the Python API step by step | [`tutorials/01_metamate_in_10_minutes.ipynb`](tutorials/01_metamate_in_10_minutes.ipynb) |
| Learn the R API step by step | [`tutorials/02_metamate_in_R.Rmd`](tutorials/02_metamate_in_R.Rmd) |
| Reproduce every figure and table | `python examples/worked_example.py` · `Rscript examples/worked_example.R` |

> **GitHub Pages:** go to *Settings → Pages → Branch `main`, folder `/docs`*. The explorer is then
> live at `https://<your-user>.github.io/MetaMate/`.

![Interactive explorer](figures/explorer.png)

---

## The idea in five sentences

1. A **cross** of parents *i × j* tells you about the **sum** of their general combining abilities, $g_i + g_j$.
2. Breeders want **differences** ("is P1 better than P5?"), i.e. contrasts $g_i - g_j$.
3. Sums can hide differences. In an even ring of crosses you can add $+c$ to every other parent and $-c$ to the rest, and no cross mean changes. **A connected network is therefore not enough.**
4. MetaMate checks the true rank condition and measures each contrast's uncertainty (**Φ**). It then rearranges a fixed budget of plots to make Φ as small as possible.
5. Because variances are never known exactly, it minimises the **worst-case** Φ over a set of plausible scenarios (Θ).

### Glossary

| Term | Plain meaning |
|---|---|
| Parent | A line used in crossing (P1, P2, …) |
| Cross | A pair of parents, *i × j* |
| Plot | One cross grown in one environment (farm) |
| GCA $g_i$ | A parent's average contribution to its offspring |
| SCA $s_{ij}$ | The extra effect specific to the pair *i × j* |
| Contrast | A comparison, e.g. $g_1 - g_5$ |
| Estimable | The data can identify the contrast at all |
| PEV | Prediction-error variance: how uncertain an estimate is |
| Φ | Mean PEV across all contrasts you care about (lower is better) |
| Θ | The set of covariance scenarios you consider plausible |

```mermaid
flowchart LR
    A[Define estimands<br/>e.g. all g_i - g_j] --> B[Build incidence B<br/>and information M_g]
    B --> C{Estimable?<br/>rank M_g = p-1}
    C -- no --> D[Add a cross that<br/>closes an odd cycle]
    D --> B
    C -- yes --> E[Compute Φ for every<br/>scenario in Θ]
    E --> F[Exchange algorithm:<br/>swap plots while<br/>worst-case Φ falls]
    F --> G[Crossing plan<br/>+ farm allocation]
```

---

## Repository map

```
MetaMate/
├── python/metamate/        Python package (NumPy only; plots need matplotlib/plotly)
│   ├── core.py             model, estimability, PEV, criteria, optimiser, simulation
│   ├── plots.py            static figures (matplotlib) + interactive report (plotly)
│   └── reml.py             unknown variances: REML fit + simulation study (SciPy)
├── python/tests/           pytest suite (13 tests)
├── R/metamate/             R package (base R only, no dependencies)
│   ├── R/core.R            same maths as core.py
│   ├── R/plots.R           base-graphics plots
│   └── tests/test-core.R   cross-checks against Python values
├── examples/               worked_example.py and worked_example.R
├── tutorials/              Jupyter notebook and R Markdown tutorial
├── docs/                   index.html (explorer), results.html (plotly report)
├── figures/                every figure as PNG and SVG
└── tables/                 every table as CSV and Markdown
```

---

## Install

**Python**

```bash
pip install -e "python[plots,reml]"
```

```python
import metamate as mm
pd = mm.spread_over_envs(mm.circulant_partial_diallel(8, 3), F=3, per_cross=2)
mm.estimability(pd, p=8, F=3)["estimable"]                # True
mm.phi(pd, 8, 3, mm.Scenario((1, 1, 1), rho_E=0.5, sigma2_s=0.5))
```

**R**

```bash
R CMD INSTALL R/metamate
```

```r
library(metamate)
pd <- mm_spread(mm_partial_diallel(8, 3), F = 3, per_cross = 2)
mm_estimability(pd, 8, 3)$estimable
mm_phi(pd, 8, 3, mm_scenario(c(1, 1, 1), rho_E = 0.5, sigma2_s = 0.5))
```

Both implementations give identical numbers (Φ = 0.617814 for the partial diallel above), and the tests check this.

---

## The mathematics

### Model

For the mean of `reps` progeny of cross $i\times j$ grown in environment $f$:

$$
y_{ijf} = \mu_f + g_{if} + g_{jf} + s_{ij} + \varepsilon_{ijf},
$$

$$
\mathbf g \sim N(\mathbf 0,\ \mathbf K_P\otimes\boldsymbol\Sigma_E),\qquad
s_{ij}\sim N(0,\sigma^2_s),\qquad
\varepsilon_{ijf}\sim N(0,\sigma^2_{e,f}/r).
$$

$\boldsymbol\Sigma_E = \sigma^2_g[(1-\rho_E)\mathbf I + \rho_E\mathbf J]$ is the genetic covariance between environments. $\mathbf K_P$ is the relationship matrix among parents (identity by default).

**Estimand:** the average GCA $\bar g_i = F^{-1}\sum_f g_{if}$ and all pairwise contrasts $\bar g_i-\bar g_j$.

### Incidence and information

Each plot contributes one row of the **unsigned** incidence matrix $\mathbf B$, with a 1 in the columns of its two parents. For a simple graph, $\mathbf B'\mathbf B = \mathbf D + \mathbf A$, the **signless Laplacian**, not the ordinary Laplacian $\mathbf D-\mathbf A$.

After absorbing environment means $\mathbf X$ with weights $\mathbf W = \mathbf R^{-1}$:

$$
\mathbf M_g = \mathbf Q'\mathbf B'\left[\mathbf W-\mathbf W\mathbf X(\mathbf X'\mathbf W\mathbf X)^{-}\mathbf X'\mathbf W\right]\mathbf B\mathbf Q,
$$

where $\mathbf Q$ is an orthonormal sum-to-zero (Helmert) basis. Every GCA contrast is estimable if and only if $\operatorname{rank}(\mathbf M_g)=p-1$.

### Result 1: connectivity is neither necessary nor sufficient

*With a single environment (common mean), every GCA contrast is estimable if and only if every connected component of the cross graph contains an odd cycle.*

**Proof sketch.** A non-estimable direction is a vector $(\delta\mu,\boldsymbol\delta)$ with $\delta\mu+\delta_i+\delta_j=0$ for every cross. Put $h_i=\delta_i+\delta\mu/2$, so that $h_i+h_j=0$ on every edge. Then $h$ alternates sign along any path. In a component with an odd cycle this forces $h\equiv0$. In a bipartite component, $h=+c$ on one side and $-c$ on the other is a free direction. Only the uniform shift $h\equiv 0,\ \delta_i=-\delta\mu/2$ remains, and it leaves contrasts unchanged. ∎

> **Credit where due.** This is the statistical reading of a known spectral-graph fact: the nullity of the
> signless Laplacian $\mathbf D+\mathbf A$ equals the number of bipartite components (Cvetković, Rowlinson & Simić, 2007).
> It is not a new theorem. What MetaMate adds is using it as a hard design constraint and an explanation in the tools.

![Estimability examples](figures/fig2_estimability.png)

Consequences you can check in the explorer:

* **A.** An even ring is connected but loses the contrast between its two halves.
* **B.** Two separate pieces that each contain a triangle are **still estimable**. However, the comparisons between pieces depend entirely on the additive model, so any SCA bias goes straight into them. MetaMate therefore requires connectivity by default (`require_connected=True`).
* **A trap:** the "ring + opposite parent" circulant with $p=6, s=3$ is $K_{3,3}$. It is connected and 3-regular, yet it is bipartite and fails. The proper Kempthorne–Curnow (1961) construction (`kempthorne_curnow(6, 3)`) uses offsets {2, 3} and passes. In the explorer, set parents to 6 and press *Ring + opposite* to see it. **Always run `estimability()`.**

With several environments, environment means can also absorb information, so MetaMate always checks the rank numerically.

**Scope of the check:** it assumes GCA effects common to all farms (the fixed-effect main-effect model). If you plan to fit environment-specific GCA as *fixed* effects, each farm must pass on its own, which is a much stricter requirement. The mixed-model criterion Φ is finite even for non-estimable designs because the prior borrows strength, so always look at the estimability verdict as well.

### Criterion

$$
\Phi(\mathbf x,\boldsymbol\theta)=\frac{1}{\sum_k w_k}\sum_k w_k\,\operatorname{Var}\!\left(\mathbf l_k'\hat{\bar{\mathbf g}}-\mathbf l_k'\bar{\mathbf g}\right),
\qquad
\mathbf C=\mathbf Z'\mathbf P\mathbf Z+\mathbf G^{-1},\quad \text{PEV}=\mathbf C^{-1}.
$$

**Robust design:**

$$
\boxed{\ \mathbf x^\star=\arg\min_{\mathbf x\in\mathcal X}\ \max_{\boldsymbol\theta\in\Theta}\ \Phi(\mathbf x,\boldsymbol\theta)\ }
$$

$\mathcal X$ is the set of designs that meet the constraints:

| Constraint | Argument (Python / R) |
|---|---|
| total plots $\sum n_{ijf}=N$ | `n_plots` |
| crossing capacity (distinct crosses) | `max_crosses` |
| plots per environment $\le K_f$ | `env_capacity` |
| parent usage $d_i^{\min}\le d_i\le d_i^{\max}$ | `min_use`, `max_use` |
| crosses that cannot be made | `forbidden` (Python) |
| estimability (rank) and connectivity | always enforced |

### Proposition 1: when does "robust" actually matter?

*$\Phi$ is non-decreasing in every residual variance $\sigma^2_{e,f}$ and in $\sigma^2_s$.*

**Proof sketch.** Increasing a variance lowers $\mathbf W$ in the Loewner order. $\mathbf Z'\mathbf P\mathbf Z$ is a Schur complement of $[\mathbf X\ \mathbf Z]'\mathbf W[\mathbf X\ \mathbf Z]$, and Schur complements preserve the Loewner order. So $\mathbf C$ decreases, PEV increases, and Φ increases. The argument for $\sigma^2_s$ is the same, through the marginal covariance. ∎

**What this means:** over a box of variances, the worst case always sits at the upper corner. Minimax over *variance magnitudes* therefore reduces to a nominal A-optimal design evaluated at that pessimistic corner. The worked example confirms this: the robust design and the "pessimistic A-optimal" design have the same worst case (0.6771). Robustness gives something genuinely new only for parameters that change the **shape** of the information: the G×E correlation $\rho_E$, the structure of $\boldsymbol\Sigma_E$ and $\mathbf K_P$, and random loss of plots. This answers the proposal's central question and shows where the research should go next (see the [roadmap](#roadmap)).

### Optimiser

The optimiser is a Fedorov-type exchange algorithm with two moves. (1) **Plot swap:** try every candidate *(cross, environment)* for every plot position and keep the best feasible swap. (2) **Cross swap:** replace all plots of one cross by a new cross in the same farms. Move 2 is essential: once the crossing capacity is full, single-plot swaps can only move plots between farms and can never change *which* crosses are made. It runs from several starts (random, partial diallel and nominal optimum). For minimax it uses an exact active-set bound: the maximum over the currently worst scenarios is a lower bound on the full maximum, so most trial designs are rejected without evaluating every scenario. It is a local search: it finds good designs, not proven optima (see the stability table below).

---

## Worked example: the novelty test

**8 parents · 3 farms · 24 plots · at most 12 crosses · each parent in 4–8 plots · at most 10 plots per farm.**
Farm C's residual variance is uncertain in [1, 6], farms A and B in [0.5, 1], the G×E correlation $\rho_E$ in [0.1, 0.9], and $\sigma^2_s=0.5$. That gives |Θ| = 16 scenarios.

| Design | Crosses | Plots A/B/C | Φ naive | Φ mean over Θ | **Φ worst over Θ** | Gain vs KC |
|---|---|---|---|---|---|---|
| Simple circulant PD (ring + opposite) | 12 | 8/8/8 | 0.618 | 0.588 | 0.789 | −2.1 % |
| **Kempthorne–Curnow PD (baseline)** | 12 | 8/8/8 | 0.603 | 0.573 | **0.773** | – |
| KC crosses, only farm allocation optimised | 12 | 10/10/4 | 0.608 | 0.558 | 0.727 | 5.9 % |
| Nominal A-optimal (assumes σ² = 1 everywhere) | 12 | 9/7/8 | 0.572 | 0.539 | 0.722 | 6.5 % |
| Pessimistic A-optimal (σ²_C = 6) | 12 | 10/10/4 | 0.582 | 0.526 | 0.677 | 12.4 % |
| **RIMate robust (minimax)** | 12 | 10/10/4 | 0.587 | 0.528 | **0.677** | **12.4 %** |

How to read it (critically):

* At the same budget, the robust design cuts the worst-case contrast uncertainty by **12.4 % vs the textbook Kempthorne–Curnow design** and by **6 % vs a naive A-optimal design**.
* **About half the gain is allocation, not crosses.** Keeping the KC crosses and only moving plots off the possibly noisy Farm C already gives 5.9 %. Changing *which* crosses are made gives the rest.
* It gives up about 2.6 % under the naive assumptions, compared with the naive optimum. That is the price of insurance.
* It equals the pessimistic-corner design, as Proposition 1 predicts.
* **Fragility:** with 20 % of plots lost at random, it lost estimability in 4 % of cases against 0 % for KC (Fig 6, `tables/plot_loss`). Its sparse Farm C makes it more exposed. Expected plot loss belongs in the criterion (roadmap).
* This is **one** example with **one** uncertainty set. It is a proof of concept, not evidence of general superiority.

**Monte-Carlo check** (2 000 simulated datasets, BLUP with the *true* variances, worst scenario):

| Design | √Φ (analytic) | RMSE (simulated) |
|---|---|---|
| Kempthorne–Curnow PD | 0.879 | 0.883 |
| Nominal A-optimal | 0.850 | 0.846 |
| RIMate robust | 0.823 | 0.816 |

The analytic criterion agrees with simulation to within about 1 %. This verifies the algebra, **not** real-world performance: a real analysis must estimate the variances (REML), and with 24 plots those estimates will be poor.

**Optimiser stability** (robust search from random starts only): it reached Φ_worst = 0.6771 from 5 of 6 seeds (the other gave 0.6779). The best of 200 random feasible designs was 0.752 and the median 0.847 (`tables/optimiser_stability`).

**R and Python agree:** `examples/worked_example.R` finds the same designs' values (0.677057 robust, 0.722131 nominal).

### Case 2: unknown variances (estimated by REML)

All the numbers above assume the variances are **known**. In a real trial they are estimated from the same 24 plots. [`examples/unknown_variance.py`](examples/unknown_variance.py) simulates 200 trials for each design and analyses each one the way a breeder would. It estimates the variances by REML (`metamate.reml.fit_reml`), predicts GCA with those estimates, and compares the predictions with the truth. Two analysis models are tried: one residual variance per farm (the true structure) and one shared residual variance (simpler, but wrong when farms differ).

![Known vs REML](figures/fig9_unknown_variance.png)

**Fig 9.** Grey: what the design criterion promises (variances known). Blue and orange: what you actually get with REML.

| True world | Design | RMSE, variances known | RMSE, REML per-farm σ² | RMSE, REML shared σ² | 95 % CI coverage (per-farm / shared) |
|---|---|---|---|---|---|
| Farm C noisy | Kempthorne–Curnow | 0.872 | 1.053 | 1.090 | 0.67 / 0.70 |
| Farm C noisy | Nominal A-optimal | 0.867 | 1.097 | 1.127 | 0.58 / 0.64 |
| Farm C noisy | **RIMate robust** | **0.835** | **1.007** | **1.013** | 0.70 / 0.78 |
| Farms equal | Kempthorne–Curnow | 0.773 | 0.916 | 0.873 | 0.68 / 0.76 |
| Farms equal | Nominal A-optimal | 0.772 | 0.950 | 0.908 | 0.60 / 0.69 |
| Farms equal | **RIMate robust** | 0.775 | 0.942 | 0.878 | 0.70 / 0.81 |

Full table, including the "KC crosses, robust allocation" design and the median variance estimates: [`tables/unknown_variance.md`](tables/unknown_variance.md).

What it shows:

1. **Estimating the variances costs more than any design choice.** RMSE rises by 11–30 % over the design criterion for every design. That is larger than the ~4 % RMSE difference between the best and worst design.
2. **The intervals are too narrow.** Nominal 95 % intervals cover the truth only 58–82 % of the time, because plug-in PEV ignores the uncertainty in the variance estimates.
3. **REML is starved of data.** 64–98 % of fits put at least one variance on its boundary, usually SCA variance = 0 or ρ = 1. With 24 plots and 6 variance parameters this is expected.
4. **The robust design keeps its lead when it matters.** When Farm C really is noisy, it has the lowest RMSE under both analyses (4–7 % below Kempthorne–Curnow). When the farms are equal it costs up to 3 % with the per-farm model, and about nothing with the shared model. Differences under about 3 % are within simulation noise.
5. **The nominal A-optimal design is the worst under REML.** It has the lowest coverage (0.58), although it looked fine when the variances were known. A design tuned for known variances can be poor for *estimating* them.
6. **The simpler analysis usually wins.** One shared residual variance gives better coverage everywhere, and lower RMSE when farms are equal, even though it is the wrong model. Parsimony pays at this size.

**Practical advice from this case.** Treat Φ as a ranking tool, not a promise of precision. Plan more plots than Φ suggests (roughly 25–70 % more plots to recover the lost precision at this trial size, since variance scales with 1/plots). Prefer a simple variance model, or use variance values from earlier trials instead of re-estimating them. Do not trust plug-in intervals from such a small trial.

### Figures

| | |
|---|---|
| ![designs](figures/fig3_designs.png) **Fig 3.** Networks and parent × farm usage. The robust design moves plots off Farm C. | ![scenarios](figures/fig4_scenarios.png) **Fig 4.** Φ in each of the 16 scenarios. Dashed lines mark each design's worst case. |
| ![pev](figures/fig5_contrast_pev.png) **Fig 5.** Uncertainty of every pairwise comparison in the worst scenario. | ![loss](figures/fig6_plot_loss.png) **Fig 6.** Robustness when 10 % or 20 % of plots fail at random. |
| ![conv](figures/fig7_convergence.png) **Fig 7.** Exchange algorithm convergence from each start. | ![spec](figures/fig8_spectrum.png) **Fig 8.** Eigenvalues of $\mathbf M_g$. Small values mark poorly measured directions. |

R produces its own versions with base graphics: `figures/R_networks.png`, `R_contrasts.png`, `R_usage.png`, `R_scenarios.png`.

All tables are in [`tables/`](tables) as CSV and Markdown: `design_comparison`, `scenario_values`, `robust_design_plots`, `plot_loss`, `monte_carlo_check`, `optimiser_stability`, `unknown_variance`. Every design is also saved as a 1-based plan (`tables/plan_*.csv`) that you can load with `read_plan()` / `mm_read_plan()`.

---

## Function reference

| Task | Python (`import metamate as mm`) | R (`library(metamate)`) |
|---|---|---|
| Build a design | `make_design(crosses, envs)` | `mm_design(i, j, f)` |
| Reference designs | `circulant_partial_diallel`, `kempthorne_curnow`, `spread_over_envs` | `mm_partial_diallel`, `mm_kempthorne_curnow`, `mm_spread` |
| Estimability | `estimability(d, p, F)` | `mm_estimability(d, p, F)` |
| Information matrix | `info_matrix_fixed` | `mm_info` |
| Scenario / Θ | `Scenario`, `scenario_grid` | `mm_scenario`, `mm_scenario_grid` |
| PEV of average GCA | `pev_gcabar` | `mm_pev` |
| Criterion Φ / worst case | `phi`, `robust_phi` | `mm_phi`, `mm_robust_phi` |
| Constraints | `Constraints(...)` | `mm_constraints(...)` |
| Optimise | `exchange_optimise(p, F, cons, objective)` | `mm_optimise(p, F, cons, objective)` |
| Objectives | `NominalObjective`, `RobustObjective` | `mm_nominal_objective`, `mm_robust_objective` |
| Simulation check | `simulate_rmse`, `drop_plots` | – |
| Unknown variances (REML) | `reml.fit_reml`, `reml.blup_gbar`, `reml.simulate_unknown_variance` (needs SciPy) | – |
| Plan files (1-based CSV, same as the explorer) | `read_plan`, `write_plan` | `mm_read_plan`, `mm_write_plan` |
| Plots | `metamate.plots.*` | `mm_plot_network`, `mm_plot_contrasts`, `mm_plot_usage`, `mm_plot_scenarios` |
| Comparison table | (see example) | `mm_compare` |

---

## Roadmap

- [x] **Phase 1: theoretical foundation.** Incidence structure, information matrix, rank conditions, Result 1.
- [x] **Phase 2: robust criterion.** Minimax Φ, Proposition 1 (when robustness is trivial).
- [x] **Phase 3: optimisation algorithm.** Exchange algorithm with an active-set bound.
- [x] **Phase 4 (small scale): validation.** The 8 × 3 example, Monte-Carlo check, plot-loss robustness.
- [x] **Unknown variances:** REML case study (Case 2).
- [ ] **Phase 4 (full): simulation study.** p ∈ {8, 12, 20, 30}, F ∈ {3, 5, 10}, budgets, AR(1)/spatial residuals, related parents.
- [ ] **Phase 5: shape uncertainty.** Robustness over unstructured/factor-analytic $\boldsymbol\Sigma_E$, uncertain $\mathbf K_P$, and *expected* plot loss as part of the criterion. Proposition 1 says this is where the novelty lies.
- [ ] **Phase 5: estimands.** SCA contrasts, tester designs, ordered (reciprocal) crosses, selfs.
- [ ] **Phase 6: application.** A real or well-documented breeding dataset; CRAN/PyPI release.

## Key references

1. Ghosh, H. (2017). Nonorthogonal optimal partial diallel cross designs for consistent estimation of heritability. *J. Japan Statistical Society*, 47, 37–58.
2. Cullis, B. R., et al. (2020). The design of early-stage plant breeding trials using genetic relatedness. *JABES*.
3. Lubanga, N., et al. (2025). Sparse testing designs for optimizing resource allocation in multi-environment cassava breeding trials. *The Plant Genome*.
4. Fernández-González, J., Metwally, S. M., & Isidro y Sánchez, J. (2026). MateR: a novel genomic mating framework. *Genetics*.
5. Kempthorne, O., & Curnow, R. N. (1961). The partial diallel cross. *Biometrics*, 17, 229–250.
6. Cvetković, D., Rowlinson, P., & Simić, S. (2007). Signless Laplacians of finite graphs. *Linear Algebra and its Applications*, 423, 155–171.

## Honest assessment

A full critical review (what was checked, what failed, what was fixed) is in [`VALIDATION.md`](VALIDATION.md).

* **Solid:** the exact criterion (validated by simulation and by matching Python, R and JavaScript to 6 digits), the rank-based estimability check, and the practical warning that regular-looking designs can silently fail.
* **Not new on its own:** the estimability condition (a known signless-Laplacian fact) and minimax over a box of variances (Proposition 1 shows it is an A-optimal design at the pessimistic corner).
* **Modest effect size:** 12 % worst-case gain over Kempthorne–Curnow in one example, about half of it from farm allocation alone.
* **Variances are not known in practice.** Case 2 shows REML inflates RMSE by 11–30 % and drops 95 % interval coverage to 58–82 % at this trial size. The design ranking mostly survives, but absolute precision does not.
* **Other assumptions that matter in practice:** Gaussian, additive GCA + SCA; GCA common to all farms for the estimability check; independent residuals within farms; no spatial or block structure yet.
* **Where a methodological paper lies:** robustness to *structural* uncertainty (G×E correlation structure, relationship matrix, expected plot loss), with designs evaluated after REML estimation of the variances. The code is structured so these can be added as new scenario types and objectives.

## Citation

See [`CITATION.cff`](CITATION.cff). MIT licence.
