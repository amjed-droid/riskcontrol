# Helpers that build calibration loss matrices for common tasks, so users
# do not have to construct the matrix by hand. Each returns an object of
# class `riskcontrol_losses` with components `losses` and `lambda`, ready
# to pass to crc_calibrate(), rcps_calibrate() or ltt_calibrate().

.new_losses <- function(losses, lambda, task, loss, monotone) {
  colnames(losses) <- format(lambda)
  structure(
    list(losses = losses, lambda = lambda, task = task, loss = loss,
         B = 1, monotone = monotone),
    class = "riskcontrol_losses"
  )
}

#' @export
print.riskcontrol_losses <- function(x, ...) {
  cat("Calibration loss matrix:", x$task, "task,", x$loss, "loss\n")
  cat("  observations :", nrow(x$losses), "\n")
  cat("  lambda values:", length(x$lambda),
      " (", format(min(x$lambda)), " to ", format(max(x$lambda)), ")\n",
      sep = "")
  cat("  loss range   : [0, 1],",
      if (x$monotone) "non-increasing in lambda\n"
      else "not monotone in lambda (use ltt_calibrate())\n")
  invisible(x)
}

.validate_grid01 <- function(lambda) {
  if (!is.numeric(lambda) || length(lambda) < 1L ||
      any(!is.finite(lambda)) || any(lambda < 0) || any(lambda > 1) ||
      anyDuplicated(lambda) ||
      (length(lambda) > 1L && any(diff(lambda) <= 0))) {
    stop("`lambda` must be a strictly increasing numeric vector in [0, 1].",
         call. = FALSE)
  }
  invisible(TRUE)
}

.validate_scores <- function(scores, y = NULL) {
  if (!is.matrix(scores) || !is.numeric(scores) ||
      nrow(scores) < 1L || ncol(scores) < 1L ||
      any(!is.finite(scores)) || any(scores < 0) || any(scores > 1)) {
    stop("`scores` must be a numeric matrix of probabilities in [0, 1] ",
         "(rows = observations, columns = labels).", call. = FALSE)
  }
  invisible(TRUE)
}

#' Loss matrix for multi-class classification
#'
#' Builds the miscoverage loss matrix for prediction sets
#' \eqn{\{k : \text{score}_k \ge 1 - \lambda\}}: larger `lambda` gives
#' larger sets and smaller loss, so the loss is non-increasing in
#' `lambda` and can be used with [crc_calibrate()] and
#' [rcps_calibrate()] as well as [ltt_calibrate()]. Controlling this loss
#' at level `alpha` is controlling the miscoverage rate of the sets.
#'
#' @param scores Numeric matrix of predicted class probabilities in
#'   `[0, 1]`; rows are calibration observations, columns are classes.
#'   Column names, if present, are used to match character or factor `y`.
#' @param y True class of each observation: integer indices in
#'   `1:ncol(scores)`, or labels matching `colnames(scores)`.
#' @param lambda Strictly increasing grid in `[0, 1]`.
#' @return An object of class `riskcontrol_losses` with components
#'   `losses` (0/1 miscoverage matrix), `lambda`, `task`, `loss`, `B`
#'   and `monotone`.
#' @examples
#' set.seed(1)
#' scores <- matrix(runif(300), nrow = 100, ncol = 3)
#' scores <- scores / rowSums(scores)
#' y <- sample(1:3, 100, replace = TRUE)
#' lm <- loss_matrix_classification(scores, y)
#' crc_calibrate(lm$losses, lm$lambda, alpha = 0.1)
#' @export
loss_matrix_classification <- function(scores, y,
                                       lambda = seq(0, 1, by = 0.01)) {
  .validate_scores(scores)
  .validate_grid01(lambda)
  n <- nrow(scores)
  if (length(y) != n) {
    stop("`y` must have one value per row of `scores`.", call. = FALSE)
  }
  if (is.factor(y)) y <- as.character(y)
  if (is.character(y)) {
    if (is.null(colnames(scores))) {
      stop("Character `y` needs `colnames(scores)` to match against.",
           call. = FALSE)
    }
    idx <- match(y, colnames(scores))
    if (anyNA(idx)) {
      stop("Some values of `y` do not match `colnames(scores)`.",
           call. = FALSE)
    }
  } else if (is.numeric(y) && all(y == round(y)) &&
             all(y >= 1) && all(y <= ncol(scores))) {
    idx <- as.integer(y)
  } else {
    stop("`y` must be integer class indices in 1:ncol(scores) or labels ",
         "matching `colnames(scores)`.", call. = FALSE)
  }
  true_score <- scores[cbind(seq_len(n), idx)]
  # Miscoverage: true class outside the set, i.e. its score < 1 - lambda.
  losses <- outer(true_score, lambda, function(s, l) as.numeric(s < 1 - l))
  .new_losses(losses, lambda, "classification", "miscoverage", TRUE)
}

#' Loss matrix for multi-label classification
#'
#' Builds a loss matrix for prediction sets
#' \eqn{\{k : \text{score}_k \ge 1 - \lambda\}}. With `loss = "fnr"` the
#' loss is the per-observation false negative rate
#' \eqn{1 - \text{recall}} (0 when the observation has no true labels),
#' which is non-increasing in `lambda` and suits [crc_calibrate()] and
#' [rcps_calibrate()]. With `loss = "fdr"` the loss is the per-observation
#' false discovery rate \eqn{1 - \text{precision}} (0 when the set is
#' empty); it is not monotone in `lambda`, so use it with
#' [ltt_calibrate()] and the Bonferroni or Holm method, not with
#' fixed-sequence testing.
#'
#' @param scores Numeric matrix of predicted label probabilities in
#'   `[0, 1]`; rows are calibration observations, columns are labels.
#' @param y Binary matrix of true labels, same dimensions as `scores`.
#' @param lambda Strictly increasing grid in `[0, 1]`.
#' @param loss `"fnr"` (default) or `"fdr"`.
#' @return An object of class `riskcontrol_losses`.
#' @examples
#' set.seed(1)
#' scores <- matrix(runif(400), nrow = 100, ncol = 4)
#' y <- matrix(rbinom(400, 1, 0.3), nrow = 100, ncol = 4)
#' lm <- loss_matrix_multilabel(scores, y)
#' rcps_calibrate(lm$losses, lm$lambda, alpha = 0.1, delta = 0.1)
#' @export
loss_matrix_multilabel <- function(scores, y,
                                   lambda = seq(0, 1, by = 0.01),
                                   loss = c("fnr", "fdr")) {
  loss <- match.arg(loss)
  .validate_scores(scores)
  .validate_grid01(lambda)
  if (!is.matrix(y) || !is.numeric(y) || !identical(dim(y), dim(scores)) ||
      any(!is.finite(y)) || any(!y %in% c(0, 1))) {
    stop("`y` must be a binary 0/1 matrix with the same dimensions as ",
         "`scores`.", call. = FALSE)
  }
  n <- nrow(scores)
  losses <- matrix(0, nrow = n, ncol = length(lambda))
  n_true <- rowSums(y)
  for (j in seq_along(lambda)) {
    predicted <- scores >= 1 - lambda[j]
    if (loss == "fnr") {
      missed <- rowSums(y == 1 & !predicted)
      losses[, j] <- ifelse(n_true > 0, missed / pmax(n_true, 1), 0)
    } else {
      n_pred <- rowSums(predicted)
      false_pos <- rowSums(y == 0 & predicted)
      losses[, j] <- ifelse(n_pred > 0, false_pos / pmax(n_pred, 1), 0)
    }
  }
  .new_losses(losses, lambda, "multi-label", loss, loss == "fnr")
}

#' Loss matrix for binary classification
#'
#' Builds a loss matrix for the rule "predict positive when
#' `scores >= 1 - lambda`". With `loss = "fnr"` the loss is 1 for a
#' missed positive and 0 otherwise, so its expectation is the joint
#' probability of a positive case being missed; it is non-increasing in
#' `lambda`. With `loss = "fpr"` the loss is 1 for a false alarm; it is
#' non-decreasing in `lambda`, so use it with [ltt_calibrate()] and the
#' Bonferroni or Holm method. To control the false negative rate among
#' positives only, pass calibration observations with `y == 1` (and
#' likewise `y == 0` for the false positive rate).
#'
#' @param scores Numeric vector of predicted probabilities of the
#'   positive class, in `[0, 1]`.
#' @param y Binary true labels, 0/1, one per observation.
#' @param lambda Strictly increasing grid in `[0, 1]`.
#' @param loss `"fnr"` (default) or `"fpr"`.
#' @return An object of class `riskcontrol_losses`.
#' @examples
#' set.seed(1)
#' scores <- runif(200)
#' y <- rbinom(200, 1, scores)
#' lm <- loss_matrix_binary(scores[y == 1], y[y == 1])
#' crc_calibrate(lm$losses, lm$lambda, alpha = 0.1)
#' @export
loss_matrix_binary <- function(scores, y,
                               lambda = seq(0, 1, by = 0.01),
                               loss = c("fnr", "fpr")) {
  loss <- match.arg(loss)
  .validate_grid01(lambda)
  if (!is.numeric(scores) || length(scores) < 1L ||
      any(!is.finite(scores)) || any(scores < 0) || any(scores > 1)) {
    stop("`scores` must be a numeric vector of probabilities in [0, 1].",
         call. = FALSE)
  }
  if (length(y) != length(scores) || any(!y %in% c(0, 1))) {
    stop("`y` must be binary 0/1 with one value per score.", call. = FALSE)
  }
  predicted <- outer(scores, lambda, function(s, l) s >= 1 - l)
  losses <- if (loss == "fnr") {
    (y == 1) * !predicted
  } else {
    (y == 0) * predicted
  }
  storage.mode(losses) <- "double"
  .new_losses(losses, lambda, "binary", loss, loss == "fnr")
}

#' Loss matrix for regression intervals
#'
#' Builds the miscoverage loss matrix for prediction intervals. Supply
#' either point predictions `pred`, giving intervals
#' \eqn{[\text{pred} - \lambda, \text{pred} + \lambda]}, or base
#' intervals `lower`/`upper` (for example from quantile regression),
#' expanded to \eqn{[\text{lower} - \lambda, \text{upper} + \lambda]}.
#' The loss is 1 when `y` falls outside the interval and is
#' non-increasing in `lambda`, so controlling it at level `alpha`
#' controls the interval miscoverage rate.
#'
#' @param y Numeric vector of true values.
#' @param lambda Strictly increasing, non-negative grid of half-widths
#'   (with `pred`) or expansion amounts (with `lower`/`upper`), on the
#'   scale of `y`.
#' @param pred Numeric vector of point predictions, or `NULL`.
#' @param lower,upper Numeric vectors of base interval endpoints, or
#'   `NULL`.
#' @return An object of class `riskcontrol_losses`.
#' @examples
#' set.seed(1)
#' y <- rnorm(200)
#' pred <- y + rnorm(200, sd = 0.5)
#' lm <- loss_matrix_regression(y, lambda = seq(0, 2, by = 0.05),
#'                              pred = pred)
#' crc_calibrate(lm$losses, lm$lambda, alpha = 0.1)
#' @export
loss_matrix_regression <- function(y, lambda, pred = NULL,
                                   lower = NULL, upper = NULL) {
  if (!is.numeric(y) || length(y) < 1L || any(!is.finite(y))) {
    stop("`y` must be a finite numeric vector.", call. = FALSE)
  }
  if (!is.numeric(lambda) || length(lambda) < 1L ||
      any(!is.finite(lambda)) || any(lambda < 0) ||
      anyDuplicated(lambda) ||
      (length(lambda) > 1L && any(diff(lambda) <= 0))) {
    stop("`lambda` must be a strictly increasing, non-negative numeric ",
         "vector.", call. = FALSE)
  }
  n <- length(y)
  if (!is.null(pred) && (is.null(lower) && is.null(upper))) {
    if (!is.numeric(pred) || length(pred) != n || any(!is.finite(pred))) {
      stop("`pred` must be a finite numeric vector with one value per ",
           "observation.", call. = FALSE)
    }
    lower <- upper <- pred
  } else if (is.null(pred) && !is.null(lower) && !is.null(upper)) {
    if (!is.numeric(lower) || !is.numeric(upper) ||
        length(lower) != n || length(upper) != n ||
        any(!is.finite(lower)) || any(!is.finite(upper)) ||
        any(lower > upper)) {
      stop("`lower` and `upper` must be finite numeric vectors with one ",
           "value per observation and lower <= upper.", call. = FALSE)
    }
  } else {
    stop("Supply either `pred`, or both `lower` and `upper`.",
         call. = FALSE)
  }
  # Distance of y outside the base interval; covered once lambda reaches it.
  outside <- pmax(lower - y, y - upper, 0)
  losses <- outer(outside, lambda, function(d, l) as.numeric(d > l))
  .new_losses(losses, lambda, "regression", "miscoverage", TRUE)
}
