# Internal input validation shared by the calibration functions.
#
# Convention used throughout the package: `losses` is a numeric matrix whose
# rows are calibration observations and whose columns correspond to the
# candidate values in `lambda`, in the same order.

.validate_losses <- function(losses, lambda, B = 1,
                             require_increasing_lambda = FALSE,
                             require_monotone_loss = FALSE) {
  if (!is.matrix(losses) || !is.numeric(losses)) {
    stop("`losses` must be a numeric matrix (rows = calibration ",
         "observations, columns = candidate lambda values).",
         call. = FALSE)
  }
  if (nrow(losses) < 1L || ncol(losses) < 1L) {
    stop("`losses` must have at least one row and one column.",
         call. = FALSE)
  }
  if (any(!is.finite(losses))) {
    stop("`losses` must not contain NA, NaN or infinite values.",
         call. = FALSE)
  }
  if (!is.numeric(lambda) || length(lambda) != ncol(losses) ||
      any(!is.finite(lambda))) {
    stop("`lambda` must be a finite numeric vector with one value per ",
         "column of `losses`.", call. = FALSE)
  }
  if (anyDuplicated(lambda)) {
    stop("`lambda` values must be distinct.", call. = FALSE)
  }
  if (require_increasing_lambda && length(lambda) > 1L &&
      any(diff(lambda) <= 0)) {
    stop("`lambda` must be strictly increasing, ordered from the least to ",
         "the most conservative value.", call. = FALSE)
  }
  if (!is.numeric(B) || length(B) != 1L || !is.finite(B) || B <= 0) {
    stop("`B`, the upper bound on the loss, must be a single positive ",
         "number.", call. = FALSE)
  }
  tol <- 1e-10 * max(1, B)
  if (any(losses < -tol) || any(losses > B + tol)) {
    stop("All losses must lie in [0, B] with B = ", format(B), ".",
         call. = FALSE)
  }
  if (require_monotone_loss && ncol(losses) > 1L) {
    increases <- losses[, -1L, drop = FALSE] -
      losses[, -ncol(losses), drop = FALSE]
    if (any(increases > tol)) {
      stop("Losses must be non-increasing in lambda for every calibration ",
           "observation; at least one row increases. Order `lambda` from ",
           "least to most conservative, or use `ltt_calibrate()`, which ",
           "does not require monotonicity.", call. = FALSE)
    }
  }
  invisible(TRUE)
}

.validate_alpha <- function(alpha, B = 1) {
  if (!is.numeric(alpha) || length(alpha) != 1L || !is.finite(alpha) ||
      alpha <= 0 || alpha >= B) {
    stop("`alpha`, the target risk level, must be a single number in ",
         "(0, B).", call. = FALSE)
  }
  invisible(TRUE)
}

.validate_delta <- function(delta) {
  if (!is.numeric(delta) || length(delta) != 1L || !is.finite(delta) ||
      delta <= 0 || delta >= 1) {
    stop("`delta`, the guarantee-failure probability, must be a single ",
         "number in (0, 1).", call. = FALSE)
  }
  invisible(TRUE)
}

#' Empirical risk over a lambda grid
#'
#' Computes the mean calibration loss for each candidate value of the
#' tuning parameter.
#'
#' @param losses Numeric matrix of calibration losses; rows are calibration
#'   observations and columns correspond to candidate parameter values.
#' @return A numeric vector with one empirical risk per column of `losses`.
#' @examples
#' losses <- matrix(c(1, 0, 0,
#'                    1, 1, 0,
#'                    0, 0, 0,
#'                    1, 0, 0), nrow = 4, byrow = TRUE)
#' empirical_risk(losses)
#' @export
empirical_risk <- function(losses) {
  if (!is.matrix(losses) || !is.numeric(losses) ||
      nrow(losses) < 1L || ncol(losses) < 1L ||
      any(!is.finite(losses))) {
    stop("`losses` must be a finite numeric matrix with at least one row ",
         "and one column.", call. = FALSE)
  }
  unname(colMeans(losses))
}

# Resolve the `losses` argument of the calibration functions: either a
# numeric matrix with explicit `lambda`, or a `riskcontrol_losses`
# object from a loss-matrix helper, which carries its own lambda and B.
.resolve_losses <- function(losses, lambda, B, B_missing) {
  if (inherits(losses, "riskcontrol_losses")) {
    if (!is.null(lambda) && !isTRUE(all.equal(lambda, losses$lambda))) {
      stop("`lambda` does not match the lambda stored in the ",
           "`riskcontrol_losses` object; omit `lambda` to use the ",
           "stored grid.", call. = FALSE)
    }
    list(losses = losses$losses, lambda = losses$lambda,
         B = if (B_missing) losses$B else B,
         monotone = losses$monotone)
  } else {
    if (is.null(lambda)) {
      stop("`lambda` is required when `losses` is a matrix; it can be ",
           "omitted only for a `riskcontrol_losses` object.",
           call. = FALSE)
    }
    list(losses = losses, lambda = lambda, B = B, monotone = NA)
  }
}
