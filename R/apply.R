#' Apply a calibrated lambda to new data
#'
#' Turns a calibrated parameter value into predictions on new data,
#' using exactly the rules the loss-matrix helpers calibrate:
#' prediction sets \\eqn{\\{k : \\text{score}_k \\ge 1 - \\lambda\\}} for
#' classification and multi-label tasks, positive decisions when
#' `score >= 1 - lambda` for binary tasks, and intervals
#' `pred +/- lambda` or `[lower - lambda, upper + lambda]` for
#' regression. `lambda` may be a number or a calibration result, in
#' which case its `lambda_hat` is used; applying a result that
#' abstained (`lambda_hat = NA`) is an error, since no value was
#' certified.
#'
#' @param scores Numeric matrix of predicted probabilities in
#'   `[0, 1]` for `prediction_sets()` (rows are observations, columns
#'   are classes or labels; column names become set labels), or a
#'   numeric vector of positive-class scores for
#'   `binary_decisions()`.
#' @param lambda A single number, or a calibration result with a
#'   non-missing `lambda_hat`.
#' @param pred Point predictions for `prediction_intervals()`.
#' @param lower,upper Base interval bounds to expand by `lambda`.
#' @return `prediction_sets()` returns a list of label vectors, one
#'   per observation. `binary_decisions()` returns a logical vector.
#'   `prediction_intervals()` returns a data frame with `lower` and
#'   `upper` columns.
#' @examples
#' set.seed(1)
#' lambda <- seq(0.5, 1, by = 0.05)
#' scores <- runif(500)
#' losses <- outer(scores, lambda, function(s, l) as.numeric(s > l))
#' fit <- rcps_calibrate(losses, lambda, alpha = 0.1, delta = 0.1)
#' binary_decisions(c(0.2, 0.9), fit)
#' prediction_intervals(pred = c(10, 20), lambda = 2.5)
#' class_scores <- matrix(runif(3 * 4), 3, 4,
#'                        dimnames = list(NULL, letters[1:4]))
#' prediction_sets(class_scores, lambda = 0.8)
#' @name apply_lambda
NULL

.lambda_value <- function(lambda) {
  if (is.list(lambda) && !is.null(lambda$lambda_hat)) {
    lambda <- lambda$lambda_hat
  }
  if (!is.numeric(lambda) || length(lambda) != 1L ||
      !is.finite(lambda)) {
    stop("`lambda` must be a single finite number or a calibration ",
         "result with a certified `lambda_hat`; an abstaining result ",
         "certifies no value to apply.", call. = FALSE)
  }
  lambda
}

.check_scores01 <- function(scores, matrix_expected) {
  ok <- if (matrix_expected) {
    is.matrix(scores) && is.numeric(scores) && nrow(scores) >= 1L &&
      ncol(scores) >= 1L
  } else {
    is.numeric(scores) && length(scores) >= 1L && !is.matrix(scores)
  }
  if (!ok || any(!is.finite(scores)) || any(scores < 0 | scores > 1)) {
    stop("`scores` must be ", if (matrix_expected) "a numeric matrix"
         else "a numeric vector",
         " of probabilities in [0, 1].", call. = FALSE)
  }
  invisible(TRUE)
}

#' @rdname apply_lambda
#' @export
prediction_sets <- function(scores, lambda) {
  .check_scores01(scores, matrix_expected = TRUE)
  lambda <- .lambda_value(lambda)
  if (lambda < 0 || lambda > 1) {
    stop("`lambda` for prediction sets must lie in [0, 1].",
         call. = FALSE)
  }
  labels <- colnames(scores)
  if (is.null(labels)) labels <- seq_len(ncol(scores))
  threshold <- 1 - lambda
  lapply(seq_len(nrow(scores)), function(i) {
    labels[scores[i, ] >= threshold]
  })
}

#' @rdname apply_lambda
#' @export
binary_decisions <- function(scores, lambda) {
  .check_scores01(scores, matrix_expected = FALSE)
  lambda <- .lambda_value(lambda)
  if (lambda < 0 || lambda > 1) {
    stop("`lambda` for binary decisions must lie in [0, 1].",
         call. = FALSE)
  }
  unname(scores >= 1 - lambda)
}

#' @rdname apply_lambda
#' @export
prediction_intervals <- function(pred = NULL, lambda,
                                 lower = NULL, upper = NULL) {
  lambda <- .lambda_value(lambda)
  if (lambda < 0) {
    stop("`lambda` for prediction intervals must be non-negative.",
         call. = FALSE)
  }
  if (!is.null(pred)) {
    if (!is.numeric(pred) || any(!is.finite(pred))) {
      stop("`pred` must be a finite numeric vector.", call. = FALSE)
    }
    data.frame(lower = pred - lambda, upper = pred + lambda)
  } else if (!is.null(lower) && !is.null(upper)) {
    if (!is.numeric(lower) || !is.numeric(upper) ||
        length(lower) != length(upper) ||
        any(!is.finite(lower)) || any(!is.finite(upper)) ||
        any(lower > upper)) {
      stop("`lower` and `upper` must be finite numeric vectors of ",
           "equal length with lower <= upper.", call. = FALSE)
    }
    data.frame(lower = lower - lambda, upper = upper + lambda)
  } else {
    stop("Supply either `pred` or both `lower` and `upper`.",
         call. = FALSE)
  }
}
