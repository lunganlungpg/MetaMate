\name{metamate-package}
\alias{metamate-package}
\alias{metamate}
\docType{package}
\title{MetaMate: robust information-optimal sparse mating designs}
\description{
Start from the genetic contrasts you need, check they are estimable
(\code{mm_estimability}), measure their uncertainty (\code{mm_phi},
\code{mm_robust_phi}) and optimise the crossing plan (\code{mm_optimise}).
Plots: \code{mm_plot_network}, \code{mm_plot_contrasts}, \code{mm_plot_usage},
\code{mm_plot_scenarios}. See the repository README for a tutorial.
}
\examples{
pd <- mm_spread(mm_partial_diallel(8, 3), F = 3, per_cross = 2)
mm_estimability(pd, 8, 3)$estimable
mm_phi(pd, 8, 3, mm_scenario(c(1, 1, 1), rho_E = 0.5, sigma2_s = 0.5))
}
