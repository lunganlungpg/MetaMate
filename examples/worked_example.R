# MetaMate worked example in R  --  run from the repository root:
#   R CMD INSTALL R/metamate
#   Rscript examples/worked_example.R
library(metamate)

p <- 8; F <- 3
env <- c("Farm A", "Farm B", "Farm C")

## 1. The uncertainty set: Farm C may be very noisy, genetic correlation unknown
scen <- mm_scenario_grid(list(c(0.5, 1), c(0.5, 1), c(1, 6)), rho_E = c(0.1, 0.9), sigma2_s = 0.5)
naive <- mm_scenario(c(1, 1, 1), rho_E = 0.5, sigma2_s = 0.5)

## 2. Resources: 24 plots, at most 12 crosses, max 10 plots per farm
cons <- mm_constraints(n_plots = 24, max_crosses = 12, env_capacity = c(10, 10, 10),
                       min_use = 4, max_use = 8)

## 3. Reference design: partial diallel, each cross on 2 farms
pd <- mm_spread(mm_kempthorne_curnow(p, 3), F, 2)   # textbook partial diallel
print(mm_estimability(pd, p, F)[c("rank", "required", "estimable")])

## 4. Optimise (a short run; the Python example uses more random starts)
nom <- mm_optimise(p, F, cons, mm_nominal_objective(p, F, naive), start = pd, n_starts = 1, seed = 3)
rob <- mm_optimise(p, F, cons, mm_robust_objective(p, F, scen), start = list(nom$design, pd),
                   n_starts = 2, seed = 5)

designs <- list(`Kempthorne-Curnow PD` = pd, `Nominal A-optimal` = nom$design, `RIMate robust` = rob$design)
tab <- mm_compare(designs, p, F, scen, nominal = naive)
print(tab, digits = 4)
dir.create("tables", showWarnings = FALSE)
write.csv(tab, "tables/R_design_comparison.csv", row.names = FALSE)

## 5. Figures
dir.create("figures", showWarnings = FALSE)
png("figures/R_networks.png", 1500, 520, res = 140)
par(mfrow = c(1, 3)); for (n in names(designs)) mm_plot_network(designs[[n]], p, main = n)
invisible(dev.off())

worst <- mm_scenario(c(1, 1, 6), rho_E = 0.9, sigma2_s = 0.5)
png("figures/R_contrasts.png", 1400, 650, res = 140)
par(mfrow = c(1, 2))
V1 <- mm_pev(pd, p, F, worst); V2 <- mm_pev(rob$design, p, F, worst)
cv <- function(V) { M <- outer(diag(V), diag(V), "+") - 2 * V; M[row(M) != col(M)] }
rng <- range(c(cv(V1), cv(V2)))   # shared colour scale so the two maps are comparable
mm_plot_contrasts(V1, "Kempthorne-Curnow PD", zlim = rng); mm_plot_contrasts(V2, "RIMate robust", zlim = rng)
invisible(dev.off())

png("figures/R_usage.png", 1400, 600, res = 140)
par(mfrow = c(1, 2))
mm_plot_usage(pd, p, F, env, "Kempthorne-Curnow PD"); mm_plot_usage(rob$design, p, F, env, "RIMate robust")
invisible(dev.off())

png("figures/R_scenarios.png", 1400, 700, res = 140)
vals <- lapply(designs, function(d) mm_robust_phi(d, p, F, scen)$values)
mm_plot_scenarios(vals, vapply(scen, metamate:::mm_label, ""))
invisible(dev.off())
cat("done: figures/R_*.png and tables/R_design_comparison.csv\n")
