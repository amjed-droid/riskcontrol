# Waudby-Smith-Ramdas upper confidence bound for the mean of losses in
# [0, 1], following Proposition 5 of Bates et al. (2021), the one-sided
# variant of the hedged capital bound of Waudby-Smith and Ramdas. With
# running estimates
#   mu_hat_i    = (1/2 + sum_{j<=i} L_j) / (1 + i),
#   sigma2_i    = (1/4 + sum_{j<=i} (L_j - mu_hat_j)^2) / (1 + i),
#   nu_i        = min(1, sqrt(2 log(1/delta) / (n sigma2_{i-1}))),
#   K_i(R)      = prod_{j<=i} (1 - nu_j (L_j - R)),
# the bound is inf{R >= 0 : max_i K_i(R) > 1/delta}. The left side is
# increasing in R, so the bound is found by bisection on log K_i.
.wsr_ucb <- function(x, delta) {
  n <- length(x)
  i <- seq_len(n)
  mu_hat <- (0.5 + cumsum(x)) / (1 + i)
  sigma2 <- (0.25 + cumsum((x - mu_hat)^2)) / (1 + i)
  # nu_i uses sigma2_{i-1}, with sigma2_0 = 1/4.
  sigma2_prev <- c(0.25, sigma2[-n])
  if (n == 1L) sigma2_prev <- 0.25
  nu <- pmin(1, sqrt(2 * log(1 / delta) / (n * sigma2_prev)))

  # max_i log K_i(R) + log(delta); the bound is its root in R. Brent's
  # method (uniroot) needs far fewer evaluations than bisection; the
  # tolerance is added back so the returned value stays on the safe
  # side of the root.
  a <- 1 - nu * x
  f <- function(R) max(cumsum(log(a + nu * R))) + log(delta)
  if (f(1) <= 0) {
    # Even R = 1 does not cross the threshold (e.g. all losses are 1);
    # the trivial bound is the only valid statement.
    return(1)
  }
  min(1, stats::uniroot(f, c(0, 1), tol = 1e-10)$root + 1e-10)
}

#' Risk-controlling prediction sets calibration
#'
#' Chooses the smallest (least conservative) value of `lambda` such that
#' an upper confidence bound on the risk stays below the target level
#' `alpha` at that value and at every more conservative grid value:
#' \deqn{\hat\lambda = \inf\{\lambda : \hat R^+(\lambda') < \alpha
#'   \ \forall \lambda' \ge \lambda\}.}
#' With i.i.d. calibration data and losses in `[0, B]` that are
#' non-increasing in `lambda`, the selected value satisfies
#' \eqn{P(R(\hat\lambda) \le \alpha) \ge 1 - \delta}, where the probability
#' is over the calibration sample (Bates, Angelopoulos, Lei, Malik and
#' Jordan, 2021). Unlike [crc_calibrate()], which controls the expected
#' loss, this is a high-probability guarantee and is correspondingly more
#' conservative. If no grid value qualifies, the procedure abstains:
#' `lambda_hat` is `NA` and `feasible` is `FALSE`.
#'
#' Three bounds are available. `"wsr"` (the default) is the
#' Waudby-Smith-Ramdas hedged capital bound, which adapts to the variance
#' of the loss and is the bound Bates et al. recommend for bounded losses;
#' it is much tighter than Hoeffding when the loss variance is small.
#' `"hoeffding"` is the simple bound
#' \eqn{\hat R^+(\lambda) = \hat R_n(\lambda)
#'   + B\sqrt{\log(1/\delta)/(2n)}},
#' included for comparison and teaching. `"bernstein"` is the empirical
#' Bernstein bound of Maurer and Pontil (2009), as used by Bates et al.
#' (2021): with \eqn{\hat\sigma^2} the sample variance of the rescaled
#' losses, \eqn{\hat R^+(\lambda) = \hat R_n(\lambda)
#'   + B\left(\sqrt{2\hat\sigma^2\log(2/\delta)/n}
#'   + 7\log(2/\delta)/(3(n-1))\right)}. It adapts to the loss variance
#' like `"wsr"` but is usually wider; it needs `n >= 2`.
#'
#' @inheritParams crc_calibrate
#' @param delta Guarantee-failure probability, a single number in `(0, 1)`.
#' @param bound Upper confidence bound to use: `"wsr"` (default),
#'   `"hoeffding"` or `"bernstein"`.
#' @return An object of class `riskcontrol_rcps`: a list with components
#'   `lambda_hat` (selected value, or `NA` if none qualifies), `index`,
#'   `feasible`, `alpha`, `delta`, `B`, `n`, `bound`, and `table`, a data
#'   frame with the empirical risk and its upper confidence bound at every
#'   grid value.
#' @references Bates, S., Angelopoulos, A. N., Lei, L., Malik, J. and
#'   Jordan, M. I. (2021). Distribution-Free, Risk-Controlling Prediction
#'   Sets. \doi{10.48550/arXiv.2101.02703}
#'
#'   Waudby-Smith, I. and Ramdas, A. (2024). Estimating Means of Bounded
#'   Random Variables by Betting. *Journal of the Royal Statistical
#'   Society: Series B*, 86(1), 1--27. \doi{10.1093/jrsssb/qkad009}
#'
#'   Maurer, A. and Pontil, M. (2009). Empirical Bernstein Bounds and
#'   Sample Variance Penalization. In *Proceedings of the 22nd Annual
#'   Conference on Learning Theory*.
#' @examples
#' set.seed(1)
#' lambda <- seq(0.5, 1, by = 0.05)
#' scores <- runif(500)
#' losses <- outer(scores, lambda, function(s, l) as.numeric(s > l))
#' rcps_calibrate(losses, lambda, alpha = 0.1, delta = 0.1)
#' rcps_calibrate(losses, lambda, alpha = 0.1, delta = 0.1,
#'                bound = "hoeffding")
#' @export
rcps_calibrate <- function(losses, lambda = NULL, alpha, delta = 0.1, B = 1,
                           bound = c("wsr", "hoeffding", "bernstein")) {
  resolved <- .resolve_losses(losses, lambda, B, missing(B))
  losses <- resolved$losses; lambda <- resolved$lambda; B <- resolved$B
  bound <- match.arg(bound)
  .validate_losses(losses, lambda, B = B,
                   require_increasing_lambda = TRUE,
                   require_monotone_loss = TRUE)
  .validate_alpha(alpha, B = B)
  .validate_delta(delta)

  n <- nrow(losses)
  risk <- empirical_risk(losses)
  ucb <- if (bound == "hoeffding") {
    risk + B * sqrt(log(1 / delta) / (2 * n))
  } else if (bound == "bernstein") {
    if (n < 2L) {
      stop("The Bernstein bound needs at least 2 calibration observations.",
           call. = FALSE)
    }
    # Empirical Bernstein bound on the rescaled [0, 1] losses.
    var_hat <- apply(losses / B, 2L, stats::var)
    risk + B * (sqrt(2 * var_hat * log(2 / delta) / n) +
                  7 * log(2 / delta) / (3 * (n - 1)))
  } else {
    # Rescale to [0, 1] losses, as required by the WSR bound.
    B * apply(losses / B, 2L, .wsr_ucb, delta = delta)
  }
  # Suffix maximum: the bound must hold at lambda and beyond it. This
  # matters for the WSR bound, whose width varies with lambda.
  suffix_max <- rev(cummax(rev(ucb)))
  ok <- suffix_max < alpha
  feasible <- any(ok)
  index <- if (feasible) which(ok)[1L] else NA_integer_

  structure(
    list(
      lambda_hat = if (feasible) lambda[index] else NA_real_,
      index = index,
      feasible = feasible,
      alpha = alpha,
      delta = delta,
      B = B,
      n = n,
      bound = bound,
      table = data.frame(
        lambda = lambda,
        empirical_risk = risk,
        upper_bound = ucb,
        satisfies = ok
      )
    ),
    class = "riskcontrol_rcps"
  )
}

#' @export
print.riskcontrol_rcps <- function(x, ...) {
  label <- switch(x$bound,
    wsr = "Waudby-Smith-Ramdas bound",
    hoeffding = "Hoeffding bound",
    bernstein = "empirical Bernstein bound"
  )
  cat("Risk-controlling prediction sets (", label, ")\n", sep = "")
  cat("  target risk alpha :", format(x$alpha), "\n")
  cat("  delta             :", format(x$delta), "\n")
  cat("  calibration n     :", x$n, "\n")
  if (x$feasible) {
    cat("  lambda_hat        :", format(x$lambda_hat), "\n")
  } else {
    cat("  lambda_hat        : none (no grid value certifies the bound;\n",
        "                      collect more calibration data or relax\n",
        "                      alpha or delta)\n", sep = "")
  }
  invisible(x)
}
