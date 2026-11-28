\name{metamate-package}
\alias{metamate-package}
\alias{metamate}
\alias{mm_design}
\alias{mm_candidates}
\alias{mm_incidence}
\alias{mm_usage}
\alias{mm_pairwise}
\alias{mm_info}
\alias{mm_estimability}
\alias{mm_scenario}
\alias{mm_scenario_grid}
\alias{mm_pev}
\alias{mm_phi}
\alias{mm_robust_phi}
\alias{mm_constraints}
\alias{mm_feasible}
\alias{mm_partial_diallel}
\alias{mm_kempthorne_curnow}
\alias{mm_spread}
\alias{mm_optimise}
\alias{mm_nominal_objective}
\alias{mm_robust_objective}
\alias{mm_read_plan}
\alias{mm_write_plan}
\alias{mm_plot_network}
\alias{mm_plot_contrasts}
\alias{mm_plot_usage}
\alias{mm_plot_scenarios}
\alias{mm_compare}
\alias{mm_components}
\docType{package}
\title{MetaMate: robust information-optimal sparse mating designs}
\description{
Start from the genetic contrasts you need, check they are estimable
(\code{mm_estimability}), measure their uncertainty (\code{mm_phi},
\code{mm_robust_phi}) and optimise the crossing plan (\code{mm_optimise}).
Plots: \code{mm_plot_network}, \code{mm_plot_contrasts}, \code{mm_plot_usage},
\code{mm_plot_scenarios}. See the repository README for a tutorial.
}
\details{
Designs are integer matrices with columns \code{i}, \code{j} (1-based parents,
\code{i < j}) and \code{f} (environment). Main steps:
\enumerate{
\item build: \code{mm_design}, \code{mm_kempthorne_curnow}, \code{mm_spread}, \code{mm_read_plan};
\item check: \code{mm_estimability} (rank of the GCA information matrix \code{mm_info});
\item measure: \code{mm_pev}, \code{mm_phi}, \code{mm_robust_phi} over \code{mm_scenario_grid};
\item optimise: \code{mm_constraints}, \code{mm_optimise} with \code{mm_nominal_objective}
or \code{mm_robust_objective};
\item report: \code{mm_compare}, \code{mm_write_plan} and the \code{mm_plot_*} functions.
}
Variances are treated as known. The estimability check assumes GCA effects common to all
environments; with environment-specific GCA each environment must be estimable on its own.
}
\examples{
pd <- mm_spread(mm_partial_diallel(8, 3), F = 3, per_cross = 2)
mm_estimability(pd, 8, 3)$estimable
mm_phi(pd, 8, 3, mm_scenario(c(1, 1, 1), rho_E = 0.5, sigma2_s = 0.5))
}
