# MetaMate: critical validation report

This file records what was checked, what was wrong, and what was fixed. Read it before trusting any
number in the README.

## 1. Verdict

| Question | Verdict |
|---|---|
| Is the maths implemented correctly? | **Yes.** Python, R and the JavaScript explorer agree to 6 digits, and simulation matches the analytic variances to within ~1 %. |
| Are the headline claims fair? | **Now yes, after corrections.** The first version compared against a weaker baseline than the textbook design and overstated the gain (14 % → 12.4 %). |
| Is the method genuinely new? | **Partly.** The estimability condition is a known graph fact, and minimax over variance ranges collapses to a standard design (Proposition 1). The open research is robustness to *structural* uncertainty. |
| Is it usable? | **Yes for exploration and teaching.** It is **not yet** a field-ready planning tool (see §5). |

## 2. Checks performed

| # | Check | Result |
|---|---|---|
| 1 | Python unit tests (`python/tests`, 13 tests) | pass |
| 2 | R tests + `R CMD check --no-manual` | pass, **0 errors / 0 warnings / 0 notes** |
| 3 | `pip install -e "python[plots]"` in a clean virtualenv | pass (was **broken**, fixed) |
| 4 | Φ for the same design: Python vs R vs JavaScript | identical (0.617814 / 0.602534 / 0.677057) |
| 5 | Analytic √Φ vs Monte-Carlo RMSE (2 000 datasets, 6 designs) | within ~1 % |
| 6 | Estimability results vs Result 1 (odd-cycle condition) | agree on rings, chords, disconnected pieces, K₃,₃, KC designs p = 5…12 |
| 7 | Optimiser stability (6 random seeds) | 5/6 reach the same best value (0.6771); the other is within 0.1 % |
| 8 | Optimised design vs 200 random feasible designs | 0.677 vs best random 0.752, median 0.847 |
| 9 | Both tutorials executed top to bottom | pass |
| 10 | REML code recovers the true variances on a large design (252 plots: ρ 0.87 vs 0.9, σ²_s 0.58 vs 0.5; RMSE within 2 % of known-variance BLUP) | pass |
| 11 | Unknown-variance study: 4 designs × 2 analysis models × 2 true worlds × 200 trials | done; see README Case 2 |
| 12 | Explorer in a headless browser: presets, p = 4…12, optimiser, dark mode, phone width | no console errors |

## 3. Problems found and fixed

| Problem | Severity | Fix |
|---|---|---|
| `pip install` failed: `pyproject.toml` pointed to a README outside the package folder | **High** (documented install did not work) | Package has its own `python/README.md` |
| Baseline was a simple ring + opposite circulant, not the textbook Kempthorne–Curnow (KC) design. The gain was reported against the weaker one (14 %). | **High** (overstated claim) | KC is now the baseline. The gain is 12.4 %. Both are shown. |
| The gain was not decomposed | Medium | New row: KC crosses with only the farm allocation optimised = 5.9 %, so about half the gain is allocation |
| The optimiser could not change *which* crosses are made once the crossing capacity was full: single-plot swaps would create a 13th cross. R found **no improvement** over KC. | **High** (algorithm weakness) | Added a cross-swap move in Python, R and JavaScript. R now matches Python exactly. |
| The "estimability theorem" was presented as new | Medium (credit) | Reworded as Result 1, credited to the signless-Laplacian nullity result (Cvetković et al. 2007) |
| No input validation: selfs (i × i) silently gave wrong incidence rows; out-of-range indices failed obscurely | Medium | `validate_design()` / `mm_design()` raise clear errors |
| R rejected duplicate plots (replicates) but Python allowed them | Low | Both allow replicates |
| Python is 0-based, R and the explorer are 1-based, and there was no common file format | Medium (usability) | `read_plan` / `write_plan` and `mm_read_plan` / `mm_write_plan` use one 1-based CSV, the same as the explorer export |
| R package: 28 undocumented exports, unused `stats` import, unavailable Suggests | Low | Explicit exports, documented aliases, clean DESCRIPTION |
| The explorer's "Partial diallel" preset was the ring + opposite circulant (which fails at p = 6) | Medium | Preset is now true KC. The trap is a separate "Ring + opposite" preset for teaching. |
| `results.html` loaded plotly from a CDN (blank offline) | Low | plotly is embedded (4.9 MB, works offline) |

## 4. Limitations that remain (by design or not yet done)

1. **Known variances: now quantified (README, Case 2).** Φ assumes known variances. When REML estimates them from the 24 plots, RMSE is 11–30 % worse than Φ promises, 95 % intervals cover only 58–82 %, and 64–98 % of fits hit a boundary. The robust design keeps the lowest RMSE when Farm C is truly noisy, and costs ≤ 3 % when farms are equal. A design criterion that accounts for variance estimation (for example, expected REML information or a Kenward–Roger-type correction) is still future work.
2. **One example.** Every effect size comes from a single 8 × 3 setting and one uncertainty set. The full factorial simulation study (roadmap, Phase 4) is not done.
3. **Fragility to plot loss.** The robust design concentrates plots on Farms A/B. At 20 % random loss it lost estimability in 4 % of cases, against 0 % for KC. The criterion does not yet include expected loss.
4. **Model scope.** Additive GCA + random SCA, compound-symmetric G×E, independent residuals within a farm, no blocks or spatial trends, no maternal/reciprocal effects, no selfs, identity relationship matrix by default.
5. **Estimability scope.** The rank check assumes GCA common to all farms. Environment-specific fixed GCA needs every farm to pass on its own.
6. **Local search.** The exchange algorithm returns good designs, not certified optima. There is no exact (MIP/SDP) bound yet.
7. **Scale.** Each Φ evaluation inverts a (pF + #crosses) matrix. This is fine for p ≤ 30 and F ≤ 5. Larger problems need sparse algebra or Woodbury updates.
8. **Proposition 1** (monotonicity) is proven only for residual and SCA variances. For ρ_E no monotonicity is claimed. In this example ρ_E = 0.9 was always the worst, but that is an observation, not a theorem.

## 5. Usability assessment

| Audience | Fit | Comment |
|---|---|---|
| Student learning mating-design statistics | **Good** | The explorer shows estimability failures visually, with plain-language reasons and a fix hint |
| Researcher prototyping a methods paper | **Good** | Small, readable NumPy/base-R code with every formula in one file and reproducible examples |
| Breeder planning a real crossing block | **Limited** | Usable for p ≤ 20 with known variance guesses. Still missing: import of real parent lists and names, costs per cross, reciprocal/maternal designs, field layout output. |

## 6. How to re-run every check

```bash
cd python && python -m pytest -q && cd ..
R CMD INSTALL R/metamate && Rscript R/metamate/tests/test-core.R
R CMD build R/metamate && R CMD check --no-manual metamate_0.1.0.tar.gz
python examples/worked_example.py      # ~80 s, regenerates figures/ tables/ docs/results.html
Rscript examples/worked_example.R      # ~30 s
python examples/unknown_variance.py    # ~8 min, REML case study (needs scipy)
```
