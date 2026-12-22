#' Spatially localized risk control
#'
#' Bridges this package with the spatial conformal prediction
#' framework of the `spconform` package (Mao, Martin and Reich,
#' 2021): calibration observations receive Gaussian kernel weights
#' `exp(-d^2 / (2 h^2))` by their distance `d` to a target location,
#' exactly as in `spconform`, and conformal risk control is then run
#' with those weights so that control is local to the target rather
#' than averaged over the whole calibration region.
#'
#' `crc_calibrate_weighted()` implements the weighted form of
#' conformal risk control (the covariate-shift extension of
#' Angelopoulos et al., 2024): it chooses the smallest `lambda` with
#' \deqn{\frac{\sum_i w_i L_i(\lambda) + w_{n+1} B}
#'            {\sum_i w_i + w_{n+1}} \le \alpha.}
#' The exact expectation guarantee of weighted CRC holds under
#' weighted exchangeability, that is when the weights are the true
#' likelihood ratio between the test and calibration distributions.
#' Spatial kernel weights are not a likelihood ratio, so with them
#' this is practical local calibration under spatial dependence, not
#' an exact guarantee; it should be read the same way as the local
#' calibration in `spconform`. `effective_sample_size()` reports how
#' concentrated the weights are,
#' \eqn{(\sum w_i)^2 / \sum w_i^2}, optionally floored, which is the
#' quantity that governs how much local information the calibration
#' really contains.
#'
#' @param coords Numeric matrix of calibration coordinates (rows are
#'   observations).
#' @param target Numeric vector giving the target location, of length
#'   `ncol(coords)`.
#' @param bandwidth Positive kernel bandwidth `h`, on the coordinate
#'   scale; `spconform::select_bandwidth()` can choose it.
#' @param weights Non-negative calibration weights, one per row of
#'   `losses`, with at least one positive value.
#' @param floor Minimum value for the effective sample size.
#' @param losses Numeric matrix of calibration losses, or a
#'   `riskcontrol_losses` object.
#' @param lambda Candidate parameter values ordered from most
#'   aggressive to safest; taken from `losses` when it is a
#'   `riskcontrol_losses` object.
#' @param alpha Target risk level in `(0, B)`.
#' @param B Upper bound on the loss.
#' @param test_weight Weight of the test point, `w_{n+1}`. The
#'   default 1 matches a kernel weight at distance zero.
#' @return `spatial_weights()` returns a numeric vector of weights in
#'   `(0, 1]`. `effective_sample_size()` returns a single number.
#'   `crc_calibrate_weighted()` returns an object of class
#'   `riskcontrol_crc` with extra fields `weights`, `test_weight`
#'   and `ess`.
#' @references
#' Mao, H., Martin, R. and Reich, B. J. (2021). Valid model-free
#' spatial prediction. Journal of the American Statistical
#' Association. The `spconform` package implements this framework.
#'
#' Angelopoulos, A. N., Bates, S., Fisch, A., Lei, L. and Schuster,
#' T. (2024). Conformal Risk Control. arXiv:2208.02814.
#' @examples
#' set.seed(1)
#' coords <- cbind(runif(500), runif(500))
#' lambda <- seq(0.5, 1, by = 0.05)
#' scores <- runif(500)
#' losses <- outer(scores, lambda, function(s, l) as.numeric(s > l))
#' w <- spatial_weights(coords, target = c(0.5, 0.5), bandwidth = 0.3)
#' effective_sample_size(w)
#' crc_calibrate_weighted(losses, lambda, weights = w, alpha = 0.1)
#' @name spatial_risk_control
NULL

#' @rdname spatial_risk_control
#' @export
spatial_weights <- function(coords, target, bandwidth) {
  if (!is.matrix(coords) || !is.numeric(coords) || nrow(coords) < 1L ||
      any(!is.finite(coords))) {
    stop("`coords` must be a finite numeric matrix.", call. = FALSE)
  }
  if (!is.numeric(target) || length(target) != ncol(coords) ||
      any(!is.finite(target))) {
    stop("`target` must be a finite numeric vector with one value ",
         "per column of `coords`.", call. = FALSE)
  }
  if (!is.numeric(bandwidth) || length(bandwidth) != 1L ||
      !is.finite(bandwidth) || bandwidth <= 0) {
    stop("`bandwidth` must be a single positive number.",
         call. = FALSE)
  }
  d2 <- rowSums(sweep(coords, 2L, target)^2)
  exp(-d2 / (2 * bandwidth^2))
}

#' @rdname spatial_risk_control
#' @export
effective_sample_size <- function(weights, floor = 1) {
  .check_weights(weights)
  if (!is.numeric(floor) || length(floor) != 1L ||
      !is.finite(floor) || floor < 0) {
    stop("`floor` must be a single non-negative number.",
         call. = FALSE)
  }
  max(floor, sum(weights)^2 / sum(weights^2))
}

.check_weights <- function(weights) {
  if (!is.numeric(weights) || length(weights) < 1L ||
      any(!is.finite(weights)) || any(weights < 0) ||
      sum(weights) <= 0) {
    stop("`weights` must be non-negative finite numbers with at ",
         "least one positive value.", call. = FALSE)
  }
  invisible(TRUE)
}

#' @rdname spatial_risk_control
#' @export
crc_calibrate_weighted <- function(losses, lambda = NULL, weights,
                                   alpha, B = 1, test_weight = 1) {
  resolved <- .resolve_losses(losses, lambda, B, missing(B))
  losses <- resolved$losses
  lambda <- resolved$lambda
  B <- resolved$B
  .validate_losses(losses, lambda, B,
                   require_increasing_lambda = TRUE,
                   require_monotone_loss = TRUE)
  .validate_alpha(alpha, B)
  .check_weights(weights)
  if (length(weights) != nrow(losses)) {
    stop("`weights` must give one weight per calibration observation.",
         call. = FALSE)
  }
  if (!is.numeric(test_weight) || length(test_weight) != 1L ||
      !is.finite(test_weight) || test_weight < 0) {
    stop("`test_weight` must be a single non-negative number.",
         call. = FALSE)
  }

  w_sum <- sum(weights)
  weighted_risk <- as.numeric(crossprod(weights, losses)) / w_sum
  adjusted <- (w_sum * weighted_risk + test_weight * B) /
    (w_sum + test_weight)
  satisfies <- adjusted <= alpha + 1e-12
  feasible <- any(satisfies)
  lambda_hat <- if (feasible) lambda[which(satisfies)[1L]]
                else lambda[length(lambda)]

  structure(
    list(
      lambda_hat = lambda_hat,
      feasible = feasible,
      alpha = alpha,
      B = B,
      n = nrow(losses),
      weights = weights,
      test_weight = test_weight,
      ess = effective_sample_size(weights),
      table = data.frame(
        lambda = lambda,
        empirical_risk = weighted_risk,
        adjusted_risk = adjusted,
        satisfies = satisfies
      )
    ),
    class = "riskcontrol_crc"
  )
}
