#' Plot a calibration result
#'
#' Plots the empirical risk over the lambda grid together with the
#' quantity each method compares against the target level `alpha`:
#' the adjusted risk for conformal risk control, the upper confidence
#' bound for risk-controlling prediction sets, and the certified
#' values for Learn then Test. For multiple risks, each risk is
#' plotted relative to its own target level, so values below the
#' horizontal line at 1 meet their target.
#'
#' @param x A calibration result from [crc_calibrate()],
#'   [rcps_calibrate()], [ltt_calibrate()] or
#'   [ltt_calibrate_multi()].
#' @param ... Further graphical parameters passed to
#'   [graphics::plot()].
#' @return The result `x`, invisibly.
#' @examples
#' set.seed(1)
#' lambda <- seq(0.5, 1, by = 0.05)
#' scores <- runif(500)
#' losses <- outer(scores, lambda, function(s, l) as.numeric(s > l))
#' plot(crc_calibrate(losses, lambda, alpha = 0.1))
#' plot(rcps_calibrate(losses, lambda, alpha = 0.1, delta = 0.1))
#' plot(ltt_calibrate(losses, lambda, alpha = 0.1, delta = 0.1,
#'                    method = "holm"))
#' @name plot.riskcontrol
NULL

.plot_risk_curve <- function(lambda, risk, bound, bound_label, alpha,
                             lambda_hat, title, ...) {
  ylim <- range(c(0, risk, bound, alpha), finite = TRUE)
  graphics::plot(lambda, risk, type = "b", pch = 16, ylim = ylim,
                 xlab = expression(lambda), ylab = "risk",
                 main = title, ...)
  graphics::lines(lambda, bound, type = "b", pch = 1, lty = 2)
  graphics::abline(h = alpha, lty = 3)
  if (is.finite(lambda_hat)) {
    graphics::abline(v = lambda_hat, lty = 3)
    graphics::points(lambda_hat, alpha, pch = 4, cex = 1.4)
  }
  graphics::legend("topright", bty = "n",
                   legend = c("empirical risk", bound_label,
                              "target alpha", "lambda_hat"),
                   lty = c(1, 2, 3, 3), pch = c(16, 1, NA, 4))
}

#' @rdname plot.riskcontrol
#' @export
plot.riskcontrol_crc <- function(x, ...) {
  .plot_risk_curve(x$table$lambda, x$table$empirical_risk,
                   x$table$adjusted_risk, "adjusted risk", x$alpha,
                   x$lambda_hat, "Conformal risk control", ...)
  invisible(x)
}

#' @rdname plot.riskcontrol
#' @export
plot.riskcontrol_rcps <- function(x, ...) {
  label <- switch(x$bound,
    wsr = "WSR upper bound",
    hoeffding = "Hoeffding upper bound",
    bernstein = "Bernstein upper bound"
  )
  .plot_risk_curve(x$table$lambda, x$table$empirical_risk,
                   x$table$upper_bound, label, x$alpha,
                   if (x$feasible) x$lambda_hat else NA_real_,
                   "Risk-controlling prediction sets", ...)
  invisible(x)
}

#' @rdname plot.riskcontrol
#' @export
plot.riskcontrol_ltt <- function(x, ...) {
  tab <- x$table
  ylim <- range(c(0, tab$empirical_risk, x$alpha), finite = TRUE)
  graphics::plot(tab$lambda, tab$empirical_risk, type = "b", pch = 16,
                 ylim = ylim, xlab = expression(lambda), ylab = "risk",
                 main = "Learn then Test", ...)
  graphics::abline(h = x$alpha, lty = 3)
  if (any(tab$certified)) {
    graphics::points(tab$lambda[tab$certified],
                     tab$empirical_risk[tab$certified],
                     pch = 1, cex = 2)
  }
  graphics::legend("topright", bty = "n",
                   legend = c("empirical risk", "target alpha",
                              "certified"),
                   lty = c(1, 3, NA), pch = c(16, NA, 1))
  invisible(x)
}

#' @rdname plot.riskcontrol
#' @export
plot.riskcontrol_ltt_multi <- function(x, ...) {
  tab <- x$table
  risk_cols <- grep("^risk_", names(tab), value = TRUE)
  ratios <- vapply(seq_along(risk_cols), function(k) {
    tab[[risk_cols[k]]] / x$alpha[k]
  }, numeric(nrow(tab)))
  if (length(risk_cols) == 1L) ratios <- matrix(ratios, ncol = 1L)
  ylim <- range(c(0, ratios, 1), finite = TRUE)
  graphics::plot(tab$lambda, ratios[, 1L], type = "b", pch = 16,
                 ylim = ylim, xlab = expression(lambda),
                 ylab = "empirical risk / target alpha",
                 main = "Learn then Test, multiple risks", ...)
  if (ncol(ratios) > 1L) {
    for (k in 2:ncol(ratios)) {
      graphics::lines(tab$lambda, ratios[, k], type = "b",
                      pch = 15 + k, lty = k)
    }
  }
  graphics::abline(h = 1, lty = 3)
  if (any(tab$certified)) {
    graphics::points(tab$lambda[tab$certified],
                     rep(1, sum(tab$certified)), pch = 1, cex = 2)
  }
  graphics::legend("topright", bty = "n",
                   legend = c(names(x$alpha), "target (ratio 1)",
                              "certified"),
                   lty = c(seq_along(risk_cols), 3, NA),
                   pch = c(15 + seq_along(risk_cols), NA, 1))
  invisible(x)
}
