# MetaMate core (base R, no dependencies)
# ---------------------------------------------------------------------------
# A design is a data.frame / integer matrix with columns i, j, f
# (1-based parents i < j, environment f). One row = one plot.
#
# Model:  y_ijf = mu_f + g_if + g_jf + s_ij + e_ijf
#         g ~ N(0, K (x) Sigma_E), s ~ N(0, sigma2_s), e ~ N(0, sigma2_e[f])
# Estimand: average GCA gbar_i and all pairwise contrasts gbar_i - gbar_j.
# Criterion Phi: mean prediction-error variance (PEV) of those contrasts.

#' Build a design matrix (columns i, j, f) from crosses and environments
#' @export
mm_design <- function(i, j, f) {
  stopifnot(length(i) == length(j), length(j) == length(f))
  if (any(i == j)) stop("selfs (i x i) are not supported by the GCA model yet")
  if (any(c(i, j, f) < 1)) stop("indices are 1-based in R")
  a <- pmin(i, j); b <- pmax(i, j)
  d <- cbind(i = as.integer(a), j = as.integer(b), f = as.integer(f))
  d
}

#' All p(p-1)/2 candidate crosses
#' @export
mm_candidates <- function(p) {
  cc <- t(utils::combn(p, 2))
  colnames(cc) <- c("i", "j")
  cc
}

#' Unsigned parent incidence matrix B (plots x parents)
#' @export
mm_incidence <- function(d, p) {
  B <- matrix(0, nrow(d), p)
  B[cbind(seq_len(nrow(d)), d[, "i"])] <- 1
  B[cbind(seq_len(nrow(d)), d[, "j"])] <- 1
  B
}

mm_envmat <- function(d, F) {
  X <- matrix(0, nrow(d), F)
  X[cbind(seq_len(nrow(d)), d[, "f"])] <- 1
  X
}

#' Number of plots each parent appears in
#' @export
mm_usage <- function(d, p) colSums(mm_incidence(d, p))

mm_ginv <- function(A, tol = 1e-10) {
  s <- svd(A)
  pos <- s$d > tol * max(s$d)
  s$v[, pos, drop = FALSE] %*% (t(s$u[, pos, drop = FALSE]) / s$d[pos])
}

# P = W - W X (X'WX)^- X'W
mm_absorb <- function(X, W) {
  XtW <- crossprod(X, W)
  W - t(XtW) %*% mm_ginv(XtW %*% X) %*% XtW
}

mm_helmert <- function(p) {
  H <- matrix(0, p, p - 1)
  for (k in 1:(p - 1)) {
    H[1:k, k] <- 1
    H[k + 1, k] <- -k
    H[, k] <- H[, k] / sqrt(sum(H[, k]^2))
  }
  H
}

#' Pairwise contrast matrix L (rows e_i - e_j)
#' @export
mm_pairwise <- function(p) {
  pr <- t(utils::combn(p, 2))
  L <- matrix(0, nrow(pr), p)
  L[cbind(seq_len(nrow(pr)), pr[, 1])] <- 1
  L[cbind(seq_len(nrow(pr)), pr[, 2])] <- -1
  L
}

#' Adjusted information matrix for GCA contrasts (fixed-effect model)
#' M_g = Q'B'[W - WF(F'WF)^- F'W]BQ
#' @export
mm_info <- function(d, p, F, sigma2_e = rep(1, F), reps = 1) {
  W <- diag(reps / sigma2_e[d[, "f"]], nrow(d))
  P <- mm_absorb(mm_envmat(d, F), W)
  B <- mm_incidence(d, p)
  Q <- mm_helmert(p)
  t(Q) %*% t(B) %*% P %*% B %*% Q
}

# ------------------------------------------------------------------ graph facts
mm_components <- function(d, p) {
  par <- seq_len(p)
  find <- function(x) { while (par[x] != x) x <- par[x]; x }
  for (r in seq_len(nrow(d))) par[find(d[r, "i"])] <- find(d[r, "j"])
  roots <- vapply(seq_len(p), find, numeric(1))
  unname(split(seq_len(p), roots))
}

mm_bipartition <- function(d, p, nodes = seq_len(p)) {
  adj <- lapply(seq_len(p), function(k) integer(0))
  for (r in seq_len(nrow(d))) {
    adj[[d[r, "i"]]] <- c(adj[[d[r, "i"]]], d[r, "j"])
    adj[[d[r, "j"]]] <- c(adj[[d[r, "j"]]], d[r, "i"])
  }
  col <- rep(NA_integer_, p)
  for (s in nodes) {
    if (!is.na(col[s])) next
    col[s] <- 0L; stack <- s
    while (length(stack)) {
      u <- stack[length(stack)]; stack <- stack[-length(stack)]
      for (v in adj[[u]]) {
        if (is.na(col[v])) { col[v] <- 1L - col[u]; stack <- c(stack, v) }
        else if (col[v] == col[u]) return(NULL)
      }
    }
  }
  col
}

#' Is every GCA contrast estimable? (rank check, not connectivity)
#'
#' Theorem (one environment): all contrasts estimable <=> every connected
#' component of the cross graph contains an odd cycle.
#' @export
mm_estimability <- function(d, p, F, tol = 1e-9) {
  ev <- eigen(mm_info(d, p, F), symmetric = TRUE, only.values = TRUE)$values
  rank <- sum(ev > tol * max(1, max(ev)))
  comps <- mm_components(d, p)
  reasons <- character(0); warnings <- character(0)
  used <- mm_usage(d, p)
  if (any(used == 0)) reasons <- c(reasons, paste("parents never crossed:", paste(which(used == 0), collapse = ", ")))
  nbip <- 0
  for (cmp in comps) {
    sub <- d[d[, "i"] %in% cmp & d[, "j"] %in% cmp, , drop = FALSE]
    col <- mm_bipartition(sub, p, cmp)
    if (!is.null(col)) {
      nbip <- nbip + 1
      if (length(cmp) > 1)
        reasons <- c(reasons, sprintf(
          "piece {%s} has no odd cycle: {%s} cannot be compared with {%s}",
          paste(cmp, collapse = ","), paste(cmp[col[cmp] == 0], collapse = ","),
          paste(cmp[col[cmp] == 1], collapse = ",")))
    }
  }
  if (rank < p - 1 && !length(reasons))
    reasons <- "environment means are confounded with parent effects"
  if (length(comps) > 1 && rank == p - 1)
    warnings <- "cross graph is disconnected: between-piece comparisons rest on the additive model only"
  list(rank = rank, required = p - 1, estimable = rank == p - 1,
       lambda_min = min(ev), connected = length(comps) == 1,
       n_bipartite_pieces = nbip, reasons = reasons, warnings = warnings)
}

# ------------------------------------------------------------------ mixed model
#' A covariance scenario theta
#' @export
mm_scenario <- function(sigma2_e, rho_E = 0.5, sigma2_g = 1, sigma2_s = 0, K = NULL) {
  list(sigma2_e = sigma2_e, rho_E = rho_E, sigma2_g = sigma2_g, sigma2_s = sigma2_s, K = K)
}

#' Uncertainty set Theta = vertices of a box
#' @export
mm_scenario_grid <- function(sigma2_e_ranges, rho_E = 0.5, sigma2_s = 0, sigma2_g = 1) {
  g <- expand.grid(c(sigma2_e_ranges, list(rho = rho_E, ss = sigma2_s)))
  F <- length(sigma2_e_ranges)
  lapply(seq_len(nrow(g)), function(r)
    mm_scenario(unlist(g[r, 1:F]), g$rho[r], sigma2_g, g$ss[r]))
}

mm_label <- function(th) sprintf("e=%s rho=%g s=%g", paste(th$sigma2_e, collapse = "/"), th$rho_E, th$sigma2_s)

#' Prediction-error covariance (p x p) of the average GCA
#' @export
mm_pev <- function(d, p, F, th, reps = 1) {
  U <- nrow(d)
  K <- if (is.null(th$K)) diag(p) else th$K
  SE <- th$sigma2_g * ((1 - th$rho_E) * diag(F) + th$rho_E)
  G <- kronecker(K, SE)
  Z <- matrix(0, U, p * F)
  Z[cbind(1:U, (d[, "i"] - 1) * F + d[, "f"])] <- 1
  Z[cbind(1:U, (d[, "j"] - 1) * F + d[, "f"])] <- Z[cbind(1:U, (d[, "j"] - 1) * F + d[, "f"])] + 1
  W <- diag(reps / th$sigma2_e[d[, "f"]], U)
  P <- mm_absorb(mm_envmat(d, F), W)
  Ginv <- solve(G)
  if (th$sigma2_s > 0) {
    key <- paste(d[, "i"], d[, "j"])
    lv <- unique(key)
    Zs <- outer(key, lv, "==") * 1
    Z <- cbind(Z, Zs)
    Gi <- matrix(0, ncol(Z), ncol(Z))
    Gi[1:(p * F), 1:(p * F)] <- Ginv
    idx <- (p * F + 1):ncol(Z)
    Gi[cbind(idx, idx)] <- 1 / th$sigma2_s
    Ginv <- Gi
  }
  C <- t(Z) %*% P %*% Z + Ginv
  pev <- solve(C)[1:(p * F), 1:(p * F)]
  A <- kronecker(diag(p), matrix(1 / F, 1, F))
  A %*% pev %*% t(A)
}

#' Phi: mean PEV of the requested contrasts (default: all pairwise)
#' @export
mm_phi <- function(d, p, F, th, reps = 1, L = mm_pairwise(p), w = rep(1, nrow(L))) {
  V <- mm_pev(d, p, F, th, reps)
  v <- rowSums((L %*% V) * L)
  sum(w * v) / sum(w)
}

#' Worst case of Phi over the uncertainty set
#' @export
mm_robust_phi <- function(d, p, F, scenarios, ...) {
  vals <- vapply(scenarios, function(th) mm_phi(d, p, F, th, ...), 0)
  list(worst = max(vals), which = which.max(vals), values = vals)
}

# ------------------------------------------------------------------ constraints & optimiser
#' Design constraints
#' @export
mm_constraints <- function(n_plots, max_crosses = NULL, env_capacity = NULL,
                           min_use = 1, max_use = NULL, require_connected = TRUE) {
  list(n_plots = n_plots, max_crosses = max_crosses, env_capacity = env_capacity,
       min_use = min_use, max_use = max_use, require_connected = require_connected)
}

mm_feasible <- function(d, p, F, cons) {
  if (nrow(d) != cons$n_plots) return(FALSE)
  if (!is.null(cons$max_crosses) && nrow(unique(d[, 1:2, drop = FALSE])) > cons$max_crosses) return(FALSE)
  load <- tabulate(d[, "f"], F)
  if (any(load == 0)) return(FALSE)
  if (!is.null(cons$env_capacity) && any(load > cons$env_capacity)) return(FALSE)
  u <- mm_usage(d, p)
  if (any(u < cons$min_use)) return(FALSE)
  if (!is.null(cons$max_use) && any(u > cons$max_use)) return(FALSE)
  if (cons$require_connected && length(mm_components(d, p)) > 1) return(FALSE)
  mm_estimability(d, p, F)$estimable
}

#' Simple circulant partial diallel (ring offsets 1..s/2, plus p/2 if s is odd)
#' Note: p = 6, s = 3 gives K(3,3), which is bipartite. Always run mm_estimability().
#' @export
mm_partial_diallel <- function(p, s) {
  stopifnot((p * s) %% 2 == 0)
  out <- NULL
  for (i in 0:(p - 1)) {
    for (k in seq_len(s %/% 2)) out <- rbind(out, sort(c(i, (i + k) %% p)))
    if (s %% 2) out <- rbind(out, sort(c(i, (i + p / 2) %% p)))
  }
  out <- unique(out) + 1L
  storage.mode(out) <- "integer"
  out <- out[order(out[, 1], out[, 2]), , drop = FALSE]
  colnames(out) <- c("i", "j")
  out
}

#' Kempthorne & Curnow (1961) partial diallel: i x (i+k), ..., i x (i+k+s-1), k = (p+1-s)/2
#' @export
mm_kempthorne_curnow <- function(p, s) {
  stopifnot((p + 1 - s) %% 2 == 0)
  k <- (p + 1 - s) / 2
  out <- NULL
  for (i in 0:(p - 1)) for (t in 0:(s - 1)) out <- rbind(out, sort(c(i, (i + k + t) %% p)))
  out <- unique(out) + 1L
  storage.mode(out) <- "integer"
  out <- out[order(out[, 1], out[, 2]), , drop = FALSE]
  colnames(out) <- c("i", "j")
  out
}

#' Plant each cross in `per_cross` environments, rotating to balance
#' @export
mm_spread <- function(crosses, F, per_cross) {
  rows <- NULL
  for (k in seq_len(nrow(crosses))) for (t in 0:(per_cross - 1))
    rows <- rbind(rows, c(crosses[k, 1], crosses[k, 2], ((k - 1 + t) %% F) + 1))
  colnames(rows) <- c("i", "j", "f")
  rows
}

#' Fedorov-style exchange optimiser (minimises `objective(d)`)
#' @param start a design (or list of designs) to start from
#' @export
mm_optimise <- function(p, F, cons, objective, start = NULL, n_starts = 3,
                        max_sweeps = 20, seed = 1, verbose = FALSE) {
  set.seed(seed)
  cand <- mm_candidates(p)
  units <- cbind(cand[rep(seq_len(nrow(cand)), each = F), ], f = rep(seq_len(F), nrow(cand)))
  starts <- if (is.null(start)) list() else if (is.list(start)) start else list(start)
  n_starts <- max(n_starts, length(starts))
  best <- NULL; best_v <- Inf; traces <- list()
  for (s in seq_len(n_starts)) {
    d <- if (s <= length(starts)) starts[[s]] else mm_random_feasible(p, F, cons)
    v <- objective(d); hist <- v
    for (sw in seq_len(max_sweeps)) {
      improved <- FALSE
      for (pos in sample(nrow(d))) {
        key <- paste(d[, 1], d[, 2], d[, 3])
        cv <- v; cu <- NULL
        for (u in sample(nrow(units))) {
          if (paste(units[u, 1], units[u, 2], units[u, 3]) %in% key) next
          tr <- d; tr[pos, ] <- units[u, ]
          if (!mm_feasible(tr, p, F, cons)) next
          tv <- objective(tr)
          if (tv < cv - 1e-12) { cv <- tv; cu <- units[u, ] }
        }
        if (!is.null(cu)) { d[pos, ] <- cu; v <- cv; improved <- TRUE; hist <- c(hist, v) }
      }
      # cross-swap move: replace all plots of one cross by a new cross (same farms)
      dc <- unique(d[, 1:2, drop = FALSE])
      for (k in seq_len(nrow(dc))) {
        rows <- d[, 1] == dc[k, 1] & d[, 2] == dc[k, 2]
        if (!any(rows)) next
        have <- paste(d[, 1], d[, 2])
        cv <- v; cc <- NULL
        for (u in seq_len(nrow(cand))) {
          if (paste(cand[u, 1], cand[u, 2]) %in% have) next
          tr <- d; tr[rows, 1] <- cand[u, 1]; tr[rows, 2] <- cand[u, 2]
          if (!mm_feasible(tr, p, F, cons)) next
          tv <- objective(tr)
          if (tv < cv - 1e-12) { cv <- tv; cc <- cand[u, ] }
        }
        if (!is.null(cc)) { d[rows, 1] <- cc[1]; d[rows, 2] <- cc[2]; v <- cv; improved <- TRUE; hist <- c(hist, v) }
      }
      if (verbose) message(sprintf("start %d sweep %d: %.5f", s, sw, v))
      if (!improved) break
    }
    traces[[s]] <- hist
    if (v < best_v) { best <- d; best_v <- v }
  }
  best <- best[order(best[, "f"], best[, "i"], best[, "j"]), ]
  list(design = best, value = best_v, traces = traces)
}

mm_random_feasible <- function(p, F, cons, tries = 5000) {
  cand <- mm_candidates(p)
  kmax <- if (is.null(cons$max_crosses)) min(nrow(cand), cons$n_plots) else cons$max_crosses
  for (t in seq_len(tries)) {
    k <- sample(ceiling(cons$n_plots / F):kmax, 1)
    ch <- cand[sample(nrow(cand), k), , drop = FALSE]
    all <- cbind(ch[rep(1:k, each = F), ], f = rep(1:F, k))
    first <- all[!duplicated(rep(1:k, each = F)), , drop = FALSE]
    first[, "f"] <- sample(F, k, replace = TRUE)
    rest <- all[sample(nrow(all)), , drop = FALSE]
    d <- unique(rbind(first, rest))[1:cons$n_plots, , drop = FALSE]
    if (mm_feasible(d, p, F, cons)) return(d)
  }
  stop("no feasible random start found; relax the constraints")
}

#' Nominal (one-scenario) objective
#' @export
mm_nominal_objective <- function(p, F, th) function(d) mm_phi(d, p, F, th)

#' Robust (minimax) objective over a list of scenarios
#' @export
mm_robust_objective <- function(p, F, scenarios) function(d) mm_robust_phi(d, p, F, scenarios)$worst

#' Read a 1-based plan CSV (parent_i, parent_j, environment) as written by the explorer
#' @export
mm_read_plan <- function(file) {
  x <- utils::read.csv(file)
  mm_design(x[[1]], x[[2]], x[[3]])
}

#' Write a plan as 1-based CSV
#' @export
mm_write_plan <- function(d, file, env_names = NULL) {
  x <- data.frame(parent_i = d[, "i"], parent_j = d[, "j"], environment = d[, "f"])
  if (!is.null(env_names)) x$environment_name <- env_names[d[, "f"]]
  utils::write.csv(x, file, row.names = FALSE)
  invisible(x)
}
