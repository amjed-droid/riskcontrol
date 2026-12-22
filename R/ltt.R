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
#' @param binary Set to `TRUE` when the loss is binary (0/1): the Bentkus
#'   term then needs no factor `e` and the p-value is tighter
#'   (Angelopoulos et al., 2022, Section 3.2). Using it for non-binary
#'   losses invalidates the p-value.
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
hb_pvalue <- function(risk_hat, n, alpha, binary = FALSE) {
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
  factor <- if (isTRUE(binary)) 1 else exp(1)
  p_bentkus <- factor * stats::pbinom(ceiling(n * risk_hat - 1e-10),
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
#' @param losses Numeric matrix of calibration losses in `[0, B]` (rows are
#'   calibration observations, columns correspond to `lambda`; no
#'   monotonicity required), or a `riskcontrol_losses` object from a
#'   loss-matrix helper, in which case `lambda` and `B` are taken from
#'   the object.
#' @param lambda Candidate parameter values ordered from most aggressive
#'   (least conservative) to safest (most conservative). The first
#'   certified value in this order is reported as `lambda_hat`.
#' @inheritParams crc_calibrate
#' @param delta FWER level, a single number in `(0, 1)`.
#' @param method Multiple-testing procedure: `"bonferroni"`, `"holm"` or
#'   `"fixed_sequence"`.
#' @param binary Set to `TRUE` when every loss is 0 or `B`, for the
#'   tighter binary Hoeffding-Bentkus p-value; see [hb_pvalue()].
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
ltt_calibrate <- function(losses, lambda = NULL, alpha, delta = 0.1, B = 1,
                          method = c("bonferroni", "holm",
                                     "fixed_sequence"),
                          binary = FALSE) {
  resolved <- .resolve_losses(losses, lambda, B, missing(B))
  losses <- resolved$losses; lambda <- resolved$lambda; B <- resolved$B
  method <- match.arg(method)
  .validate_losses(losses, lambda, B = B)
  .validate_alpha(alpha, B = B)
  .validate_delta(delta)

  n <- nrow(losses)
  risk <- empirical_risk(losses)
  # Rescale to [0, 1] losses, as required by the Hoeffding-Bentkus bound.
  if (isTRUE(binary) && !all(losses %in% c(0, B))) {
    stop("`binary = TRUE` but `losses` contains values other than 0 and B.",
         call. = FALSE)
  }
  p_values <- hb_pvalue(risk / B, n = n, alpha = alpha / B,
                        binary = binary)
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


#' Learn then Test calibration for multiple simultaneous risks
#'
#' Certifies candidate parameter values that control several risks at
#' once. For risk `k` with target level `alpha[k]`, the hypothesis
#' \eqn{H_{jk}: R_k(\lambda_j) > \alpha_k} is tested with a
#' Hoeffding-Bentkus p-value, and all `length(lambda) * length(alpha)`
#' hypotheses are tested jointly with a family-wise error rate (FWER)
#' controlling procedure at level `delta`. A value `lambda[j]` is
#' certified only when every one of its risk hypotheses is rejected, so
#' with probability at least `1 - delta` every certified value
#' simultaneously satisfies \eqn{R_k(\lambda) \le \alpha_k} for all
#' `k` (Angelopoulos, Bates, Candes, Jordan and Lei, 2022, Section 3.3).
#' A typical use is controlling a false negative rate and a false
#' discovery rate together, where no single monotone loss exists.
#'
#' For `method = "fixed_sequence"`, hypotheses are tested starting from
#' the safest grid value and moving towards more aggressive values,
#' testing all risks at one value before moving to the next, and
#' stopping at the first non-rejection; the certified set is then a
#' suffix of the grid. Order `lambda` from most aggressive to safest,
#' as in [ltt_calibrate()].
#'
#' @param losses_list A list of loss matrices, one per risk, each with
#'   the same number of rows (calibration observations) and one column
#'   per value of `lambda`. Named lists give named risks in the output.
#' @param lambda Candidate parameter values ordered from most aggressive
#'   (least conservative) to safest (most conservative).
#' @param alpha Target risk levels, one per element of `losses_list`
#'   (a single value is recycled).
#' @param delta FWER level, a single number in `(0, 1)`.
#' @param B Upper bounds on the losses, one per risk (a single value is
#'   recycled).
#' @param method Multiple-testing procedure: `"bonferroni"`, `"holm"` or
#'   `"fixed_sequence"`.
#' @param binary Set to `TRUE` when every loss in every matrix is 0 or
#'   its bound `B`, for the tighter binary Hoeffding-Bentkus p-value.
#' @return An object of class `riskcontrol_ltt_multi`: a list with
#'   components `lambda_hat` (first certified value, or `NA`),
#'   `certified`, `index`, `feasible`, `alpha`, `delta`, `B`, `n`,
#'   `method`, and `table`, a data frame with one row per grid value,
#'   the empirical risk and p-value of every risk, and the
#'   certification status.
#' @references Angelopoulos, A. N., Bates, S., Candes, E. J., Jordan,
#'   M. I. and Lei, L. (2022). Learn then Test: Calibrating Predictive
#'   Algorithms to Achieve Risk Control. \doi{10.48550/arXiv.2110.01052}
#' @examples
#' set.seed(1)
#' lambda <- seq(0.5, 1, by = 0.05)
#' scores <- runif(500)
#' # Risk 1: miscoverage. Risk 2: a stricter loss, 1{score > lambda - 0.1}.
#' losses1 <- outer(scores, lambda, function(s, l) as.numeric(s > l))
#' losses2 <- outer(scores, lambda, function(s, l) as.numeric(s > l - 0.1))
#' ltt_calibrate_multi(list(miscoverage = losses1, strict = losses2),
#'                     lambda, alpha = c(0.1, 0.2), delta = 0.1,
#'                     method = "holm", binary = TRUE)
#' @export
ltt_calibrate_multi <- function(losses_list, lambda = NULL, alpha, delta = 0.1,
                                B = 1,
                                method = c("bonferroni", "holm",
                                           "fixed_sequence"),
                                binary = FALSE) {
  method <- match.arg(method)
  if (!is.list(losses_list) || length(losses_list) < 1L) {
    stop("`losses_list` must be a non-empty list of loss matrices.",
         call. = FALSE)
  }
  # Elements may be riskcontrol_losses objects carrying their own grid.
  if (any(vapply(losses_list, inherits, logical(1),
                 "riskcontrol_losses"))) {
    grids <- lapply(losses_list, function(x) {
      if (inherits(x, "riskcontrol_losses")) x$lambda else lambda
    })
    if (is.null(lambda)) lambda <- grids[[1L]]
    if (!all(vapply(grids, function(g) isTRUE(all.equal(g, lambda)),
                    logical(1)))) {
      stop("All risks must share the same `lambda` grid.", call. = FALSE)
    }
    losses_list <- lapply(losses_list, function(x) {
      if (inherits(x, "riskcontrol_losses")) x$losses else x
    })
  }
  if (is.null(lambda)) {
    stop("`lambda` is required when `losses_list` contains matrices.",
         call. = FALSE)
  }
  K <- length(losses_list)
  risk_names <- names(losses_list)
  if (is.null(risk_names) || any(risk_names == "")) {
    risk_names <- paste0("risk", seq_len(K))
  }
  if (length(alpha) == 1L) alpha <- rep(alpha, K)
  if (length(B) == 1L) B <- rep(B, K)
  if (length(alpha) != K || length(B) != K) {
    stop("`alpha` and `B` must have one value per risk.", call. = FALSE)
  }
  for (k in seq_len(K)) {
    .validate_losses(losses_list[[k]], lambda, B = B[k])
    .validate_alpha(alpha[k], B = B[k])
    if (isTRUE(binary) && !all(losses_list[[k]] %in% c(0, B[k]))) {
      stop("`binary = TRUE` but risk ", k,
           " contains values other than 0 and its B.", call. = FALSE)
    }
  }
  .validate_delta(delta)
  ns <- vapply(losses_list, nrow, integer(1))
  if (length(unique(ns)) != 1L) {
    stop("All loss matrices must have the same number of rows.",
         call. = FALSE)
  }
  n <- ns[1L]
  m <- length(lambda)

  risks <- vapply(losses_list, empirical_risk, numeric(m))
  if (K == 1L) risks <- matrix(risks, ncol = 1L)
  p_values <- matrix(NA_real_, nrow = m, ncol = K)
  for (k in seq_len(K)) {
    p_values[, k] <- hb_pvalue(risks[, k] / B[k], n = n,
                               alpha = alpha[k] / B[k], binary = binary)
  }
  colnames(risks) <- colnames(p_values) <- risk_names

  rejected <- if (method == "fixed_sequence") {
    # Test safest lambda first, all risks at one lambda before moving
    # to the next; flatten in that order, reject a prefix, reshape back.
    ord <- as.vector(t(matrix(seq_len(m * K), nrow = m, byrow = TRUE)[
      rev(seq_len(m)), , drop = FALSE]))
    rej_flat <- .ltt_reject(as.vector(t(p_values))[ord], delta, method)
    rej <- logical(m * K)
    rej[ord] <- rej_flat
    matrix(rej, nrow = m, byrow = TRUE)
  } else {
    matrix(.ltt_reject(as.vector(p_values), delta, method),
           nrow = m, ncol = K)
  }
  certified <- rowSums(rejected) == K
  feasible <- any(certified)
  index <- if (feasible) which(certified)[1L] else NA_integer_

  table <- data.frame(lambda = lambda, certified = certified)
  for (k in seq_len(K)) {
    table[[paste0("risk_", risk_names[k])]] <- risks[, k]
    table[[paste0("p_", risk_names[k])]] <- p_values[, k]
  }

  structure(
    list(
      lambda_hat = if (feasible) lambda[index] else NA_real_,
      certified = lambda[certified],
      index = index,
      feasible = feasible,
      alpha = stats::setNames(alpha, risk_names),
      delta = delta,
      B = stats::setNames(B, risk_names),
      n = n,
      method = method,
      table = table
    ),
    class = "riskcontrol_ltt_multi"
  )
}

#' @export
print.riskcontrol_ltt_multi <- function(x, ...) {
  cat("Learn then Test, multiple risks (", x$method, ")\n", sep = "")
  cat("  risks             :",
      paste(sprintf("%s <= %s", names(x$alpha), format(x$alpha)),
            collapse = ", "), "\n")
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
