# Base-R plots for MetaMate (no packages needed)
.mm_col <- list(ink = "#191919", ink2 = "#666666", grid = "#e6e6e6",
                series = c("#257de0", "#f47230", "#00b894"),
                seq = c("#eef5fe", "#cce3fd", "#9dc8f7", "#6aabf1", "#338ced", "#2370cd", "#1757ac", "#0e3d7e"))

#' Draw the crossing network (parents on a circle, width = plots per cross)
#' @export
mm_plot_network <- function(d, p, main = "", node_col = NULL) {
  a <- pi / 2 - 2 * pi * (0:(p - 1)) / p
  xy <- cbind(cos(a), sin(a))
  key <- paste(d[, "i"], d[, "j"])
  tab <- table(key)
  op <- par(mar = c(1, 1, 3, 1)); on.exit(par(op))
  plot(NA, xlim = c(-1.3, 1.3), ylim = c(-1.3, 1.3), asp = 1, axes = FALSE, xlab = "", ylab = "",
       main = main, col.main = .mm_col$ink)
  for (k in names(tab)) {
    ij <- as.integer(strsplit(k, " ")[[1]])
    segments(xy[ij[1], 1], xy[ij[1], 2], xy[ij[2], 1], xy[ij[2], 2],
             lwd = 1 + 2 * tab[[k]], col = adjustcolor(.mm_col$ink2, 0.55))
  }
  use <- mm_usage(d, p)
  cols <- if (is.null(node_col)) .mm_col$series[1] else node_col
  points(xy, pch = 21, bg = cols, col = "white", cex = 3.2 + 0.15 * use, lwd = 2)
  text(xy, labels = paste0("P", 1:p), col = "white", font = 2, cex = 0.75)
  invisible(xy)
}

#' Heatmap of Var(gbar_i - gbar_j)
#' @export
mm_plot_contrasts <- function(pev, main = "Var(g_i - g_j)", zlim = NULL) {
  p <- nrow(pev)
  V <- outer(diag(pev), diag(pev), "+") - 2 * pev
  diag(V) <- NA
  if (is.null(zlim)) zlim <- range(V, na.rm = TRUE)
  pal <- colorRampPalette(.mm_col$seq)(64)
  op <- par(mar = c(3, 3, 3, 1)); on.exit(par(op))
  image(1:p, 1:p, t(V)[, p:1], col = pal, zlim = zlim, axes = FALSE, xlab = "", ylab = "",
        main = sprintf("%s  (mean %.3f)", main, mean(V, na.rm = TRUE)))
  axis(1, 1:p, paste0("P", 1:p), tick = FALSE, cex.axis = 0.8)
  axis(2, 1:p, paste0("P", p:1), tick = FALSE, las = 1, cex.axis = 0.8)
  for (i in 1:p) for (j in 1:p) if (i != j) {
    v <- V[i, j]
    text(j, p + 1 - i, sprintf("%.2f", v), cex = 0.6,
         col = if ((v - zlim[1]) / diff(zlim) > 0.55) "white" else .mm_col$ink)
  }
  invisible(V)
}

#' Parent usage per environment (stacked bars)
#' @export
mm_plot_usage <- function(d, p, F, env_names = paste("Env", 1:F), main = "Parent usage") {
  U <- matrix(0, F, p)
  for (r in seq_len(nrow(d))) {
    U[d[r, "f"], d[r, "i"]] <- U[d[r, "f"], d[r, "i"]] + 1
    U[d[r, "f"], d[r, "j"]] <- U[d[r, "f"], d[r, "j"]] + 1
  }
  pal <- c(.mm_col$series, "#f2a600")[1:F]
  op <- par(mar = c(3, 3, 3, 1)); on.exit(par(op))
  barplot(U, names.arg = paste0("P", 1:p), col = pal, border = "white", main = main,
          las = 1, legend.text = env_names, args.legend = list(bty = "n", x = "topright", horiz = TRUE))
  invisible(U)
}

#' Phi of several designs under every scenario
#' @export
mm_plot_scenarios <- function(values, labels = NULL, main = "Phi under every scenario") {
  m <- do.call(cbind, values)
  n <- nrow(m)
  op <- par(mar = c(7, 4.5, 3, 1)); on.exit(par(op))
  plot(NA, xlim = c(0.5, n + 0.5), ylim = range(m) * c(1, 1.1), xaxt = "n", las = 1,
       xlab = "", ylab = "Phi (lower is better)", main = main)
  abline(h = pretty(range(m)), col = .mm_col$grid)
  for (k in seq_len(ncol(m))) {
    points(seq_len(n) + (k - 2) * 0.15, m[, k], pch = 21, bg = .mm_col$series[k], col = "white", cex = 1.6)
    abline(h = max(m[, k]), lty = 2, col = .mm_col$series[k])
  }
  if (!is.null(labels)) axis(1, seq_len(n), labels, las = 2, cex.axis = 0.6, tick = FALSE)
  legend("topleft", names(values), pt.bg = .mm_col$series[seq_len(ncol(m))], pch = 21, col = "white",
         pt.cex = 1.6, bty = "n", horiz = TRUE)
}

#' Summary table comparing designs
#' @export
mm_compare <- function(designs, p, F, scenarios, nominal = NULL) {
  do.call(rbind, lapply(names(designs), function(n) {
    d <- designs[[n]]
    r <- mm_robust_phi(d, p, F, scenarios)
    data.frame(design = n, crosses = nrow(unique(d[, 1:2, drop = FALSE])), plots = nrow(d),
               plots_per_env = paste(tabulate(d[, "f"], F), collapse = "/"),
               phi_nominal = if (is.null(nominal)) NA else mm_phi(d, p, F, nominal),
               phi_mean = mean(r$values), phi_worst = r$worst,
               estimable = mm_estimability(d, p, F)$estimable)
  }))
}
