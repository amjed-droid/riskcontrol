#' Hoeffding-Bentkus p-value for a risk hypothesis
#'
#' Computes a finite-sample valid p-value for the null hypothesis
#' \eqn{H: R(\lambda) > \alpha}, where \eqn{R(\lambda)} is the expected
#' loss, from the empirical risk \eqn{\hat R} on `n` i.i.d. calibration
#' observations with losses in `[0, 1]`:
#' \deqn{p^{HB} = \min\left(\exp\{-n h_1(\hat R \wedge \alpha, \alpha)\},
#'   \ e \, P(\mathrm{Bin}(n, \alpha) \le \lceil n\hat R\rceil)\right),}
#' where \eqn{h_1(a, b) = a\log(a/b) + (1-a)\log((1-a)/(1-b))} is the
#' binary Kullback-Leibler divergence (Angelopoulos, Bates, Candes, Jordan
#' and Lei, 2022, Proposition 1). Small p-values are evidence that the risk
#' is controlled at level `alpha`.
#'
#' @param risk_hat Empirical risk(s), each in `[0, 1]`.
#' @param n Calibration sample size (a single positive integer).
#' @param alpha Target risk level, a single number in `(0, 1)`.
#' @return A numeric vector of p-values in `[0, 1]`, the same length as
#'   `risk_hat`.
#' @references Angelopoulos, A. N., Bates, S., Candes, E. J., Jordan, M. I.
#'   and Lei, L. (2022). Learn then Test: Calibrating Predictive Algorithms
#'   to Achieve Risk Control. \doi{10.48550/arXiv.2110.01052}
#' @examples
#' hb_pvalue(risk_hat = c(0.02, 0.05, 0.09, 0.12), n = 500, alpha = 0.1)
#' @export
hb_pvalue <- function(risk_hat, n, alpha) {
  if (!is.numeric(risk_hat) || length(risk_hat) < 1L ||
      any(!is.finite(risk_hat)) || any(risk_hat < 0 | risk_hat > 1)) {
    stop("`risk_hat` must contain finite values in [0, 1].", call. = FALSE)
  }
  if (!is.numeric(n) || length(n) != 1L || !is.finite(n) ||
      n < 1 || n != round(n)) {
    stop("`n` must be a single positive integer.", call. = FALSE)
  }
  .validate_alpha(alpha, B = 1)

  a <- pmin(risk_hat, alpha)
  # Binary KL divergence h1(a, alpha), with 0 * log(0) taken as 0.
  term1 <- ifelse(a == 0, 0, a * log(a / alpha))
  term2 <- (1 - a) * log((1 - a) / (1 - alpha))
  p_hoeffding <- exp(-n * (term1 + term2))
  # The small offset protects the ceiling against floating-point noise when
  # n * risk_hat is mathematically an integer.
  p_bentkus <- exp(1) * stats::pbinom(ceiling(n * risk_hat - 1e-10),
                                      size = n, prob = alpha)
  pmin(1, p_hoeffding, p_bentkus)
}

# FWER-controlling rejection rules. Each returns a logical vector marking
# the rejected null hypotheses, in the original order.
.ltt_reject <- function(p, delta, method) {
  m <- length(p)
  switch(method,
    bonferroni = p <= delta / m,
    holm = {
      ord <- order(p)
      thresholds <- delta / (m - seq_len(m) + 1)
      # Step down: reject while the ordered p-values pass their thresholds,
      # and stop permanently at the first failure.
      passes <- p[ord] <= thresholds
      first_failure <- match(FALSE, passes)
      n_reject <- if (is.na(first_failure)) m else first_failure - 1L
      rejected <- logical(m)
      if (n_reject > 0L) rejected[ord[seq_len(n_reject)]] <- TRUE
      rejected
    },
    fixed_sequence = {
      # Test in the supplied order at level delta; stop at the first
      # non-rejection. Everything before it is certified.
      passes <- p <= delta
      first_failure <- match(FALSE, passes)
      n_reject <- if (is.na(first_failure)) m else first_failure - 1L
      rejected <- seq_len(m) <= n_reject
      rejected
    },
    stop("Unknown method: ", method, call. = FALSE)
  )
}

#' Learn then Test calibration
#'
#' Certifies candidate parameter values whose risk is controlled at level
#' `alpha`, by testing \eqn{H_j: R(\lambda_j) > \alpha} for each grid value
#' with a Hoeffding-Bentkus p-value and applying a family-wise error rate
#' (FWER) controlling procedure at level `delta`. With i.i.d. calibration
#' data and losses in `[0, B]`, every certified value simultaneously
#' satisfies \eqn{R(\lambda) \le \alpha} with probability at least
#' \eqn{1 - \delta} over the calibration sample, so any certified value may
#' be selected, even using the same data (Angelopoulos, Bates, Candes,
#' Jordan and Lei, 2022, Theorem 1). Unlike [crc_calibrate()] and
#' [rcps_calibrate()], the loss need not be monotone in `lambda`, which
#' makes this framework suitable for risks such as the false discovery
#' rate. For `method = "fixed_sequence"`, order `lambda` from the most
#' aggressive (least conservative) to the safest (most conservative)
#' value: testing starts from the safest end and moves towards more
#' aggressive values, stopping at the first value that cannot be
#' certified, so the certified set is a suffix of the grid.
#'
#' @param losses Numeric matrix of calibration losses in `[0, B]`; rows are
#'   calibration observations and columns correspond to `lambda`. No
#'   monotonicity is required.
#' @param lambda Candidate parameter values ordered from most aggressive
#'   (least conservative) to safest (most conservative). The first
#'   certified value in this order is reported as `lambda_hat`.
#' @inheritParams crc_calibrate
#' @param delta FWER level, a single number in `(0, 1)`.
#' @param method Multiple-testing procedure: `"bonferroni"`, `"holm"` or
#'   `"fixed_sequence"`.
#' @return An object of class `riskcontrol_ltt`: a list with components
#'   `lambda_hat` (first certified value in the supplied order, or `NA` if
#'   none is certified), `certified` (all certified values), `index`,
#'   `feasible`, `alpha`, `delta`, `B`, `n`, `method`, and `table`, a data
#'   frame with the empirical risk, p-value and certification status at
#'   every grid value.
#' @references Angelopoulos, A. N., Bates, S., Candes, E. J., Jordan, M. I.
#'   and Lei, L. (2022). Learn then Test: Calibrating Predictive Algorithms
#'   to Achieve Risk Control. \doi{10.48550/arXiv.2110.01052}
#' @examples
#' set.seed(1)
#' lambda <- seq(0.5, 1, by = 0.05)
#' scores <- runif(500)
#' losses <- outer(scores, lambda, function(s, l) as.numeric(s > l))
#' ltt_calibrate(losses, lambda, alpha = 0.1, delta = 0.1,
#'               method = "fixed_sequence")
#' @export
ltt_calibrate <- function(losses, lambda, alpha, delta = 0.1, B = 1,
                          method = c("bonferroni", "holm",
                                     "fixed_sequence")) {
  method <- match.arg(method)
  .validate_losses(losses, lambda, B = B)
  .validate_alpha(alpha, B = B)
  .validate_delta(delta)

  n <- nrow(losses)
  risk <- empirical_risk(losses)
  # Rescale to [0, 1] losses, as required by the Hoeffding-Bentkus bound.
  p_values <- hb_pvalue(risk / B, n = n, alpha = alpha / B)
  certified <- if (method == "fixed_sequence") {
    # Test from the safest end of the grid towards more aggressive values.
    rev(.ltt_reject(rev(p_values), delta, method))
  } else {
    .ltt_reject(p_values, delta, method)
  }
  feasible <- any(certified)
  index <- if (feasible) which(certified)[1L] else NA_integer_

  structure(
    list(
      lambda_hat = if (feasible) lambda[index] else NA_real_,
      certified = lambda[certified],
      index = index,
      feasible = feasible,
      alpha = alpha,
      delta = delta,
      B = B,
      n = n,
      method = method,
      table = data.frame(
        lambda = lambda,
        empirical_risk = risk,
        p_value = p_values,
        certified = certified
      )
    ),
    class = "riskcontrol_ltt"
  )
}

#' @export
print.riskcontrol_ltt <- function(x, ...) {
  cat("Learn then Test (", x$method, ")\n", sep = "")
  cat("  target risk alpha :", format(x$alpha), "\n")
  cat("  delta (FWER)      :", format(x$delta), "\n")
  cat("  calibration n     :", x$n, "\n")
  if (x$feasible) {
    cat("  certified lambda  :",
        paste(format(x$certified), collapse = ", "), "\n")
    cat("  lambda_hat        :", format(x$lambda_hat),
        "(first certified)\n")
  } else {
    cat("  certified lambda  : none\n")
  }
  invisible(x)
}
