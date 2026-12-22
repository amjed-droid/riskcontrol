#' Group-conditional risk control
#'
#' Calibrates separately within each group, so the risk guarantee
#' holds inside every group rather than only on average over the
#' pooled population. This is the risk-control analogue of Mondrian
#' conformal prediction: groups with harder prediction problems
#' receive more conservative parameter values than easier groups.
#'
#' Each group is calibrated with [crc_calibrate()],
#' [rcps_calibrate()] or [ltt_calibrate()] on its own calibration
#' rows, so each group's guarantee is exactly that method's guarantee
#' conditional on group membership, provided calibration and test
#' observations are exchangeable (CRC) or i.i.d. (RCPS, LTT) within
#' each group. For the high-probability methods, `simultaneous = TRUE`
#' (the default) splits `delta` evenly over the groups by Bonferroni,
#' so all groups' guarantees hold simultaneously with probability at
#' least `1 - delta`; with `simultaneous = FALSE` each group uses the
#' full `delta` and the guarantees hold group by group. For CRC the
#' guarantee is in expectation within each group and needs no split.
#'
#' Small groups may not certify any value under RCPS or LTT; this is
#' reported per group in the summary table rather than hidden.
#'
#' @param losses Numeric matrix of calibration losses, or a
#'   `riskcontrol_losses` object.
#' @param lambda Candidate parameter values ordered from most
#'   aggressive to safest; taken from `losses` when it is a
#'   `riskcontrol_losses` object.
#' @param group Group membership of each calibration observation: a
#'   vector of length `nrow(losses)` (factor, character or numeric).
#' @param alpha Target risk level, the same for every group, or a
#'   named vector with one level per group.
#' @param delta Guarantee-failure probability for RCPS and LTT.
#' @param B Upper bound on the loss.
#' @param method Calibration method: `"crc"`, `"rcps"` or `"ltt"`.
#' @param simultaneous Split `delta` over groups for a simultaneous
#'   guarantee (RCPS and LTT only).
#' @param ... Further arguments passed to the calibration function,
#'   such as `bound` for RCPS or `method`/`binary` for LTT. For LTT
#'   the multiple-testing method is passed as `ltt_method` to avoid
#'   clashing with `method` here.
#' @return An object of class `riskcontrol_groups`: a list with
#'   `results` (the per-group calibration objects, named by group),
#'   `table` (one row per group with its size, selected lambda and
#'   feasibility), `method`, `alpha`, `delta` and `simultaneous`.
#' @examples
#' set.seed(1)
#' lambda <- seq(0.5, 1, by = 0.05)
#' group <- rep(c("easy", "hard"), each = 500)
#' scores <- c(runif(500, 0, 0.8), runif(500, 0.2, 1))
#' losses <- outer(scores, lambda, function(s, l) as.numeric(s > l))
#' calibrate_by_group(losses, lambda, group, alpha = 0.1, method = "crc")
#' calibrate_by_group(losses, lambda, group, alpha = 0.1,
#'                    method = "rcps", delta = 0.1)
#' @export
calibrate_by_group <- function(losses, lambda = NULL, group, alpha,
                               delta = 0.1, B = 1,
                               method = c("crc", "rcps", "ltt"),
                               simultaneous = TRUE, ...) {
  method <- match.arg(method)
  resolved <- .resolve_losses(losses, lambda, B, missing(B))
  losses <- resolved$losses
  lambda <- resolved$lambda
  B <- resolved$B
  if (length(group) != nrow(losses) || anyNA(group)) {
    stop("`group` must give a non-missing group for every calibration ",
         "observation.", call. = FALSE)
  }
  group <- factor(group)
  groups <- levels(group)
  G <- length(groups)
  if (length(alpha) == 1L) {
    alpha <- stats::setNames(rep(alpha, G), groups)
  } else if (!is.null(names(alpha)) && all(groups %in% names(alpha))) {
    alpha <- alpha[groups]
  } else if (length(alpha) == G) {
    alpha <- stats::setNames(alpha, groups)
  } else {
    stop("`alpha` must be a single value or one value per group.",
         call. = FALSE)
  }
  delta_group <- if (simultaneous && method != "crc") delta / G else delta

  dots <- list(...)
  results <- lapply(groups, function(g) {
    rows <- group == g
    sub <- losses[rows, , drop = FALSE]
    if (method == "crc") {
      crc_calibrate(sub, lambda, alpha = alpha[[g]], B = B)
    } else if (method == "rcps") {
      do.call(rcps_calibrate,
              c(list(sub, lambda, alpha = alpha[[g]],
                     delta = delta_group, B = B), dots))
    } else {
      ltt_method <- if (!is.null(dots$ltt_method)) dots$ltt_method
                    else "holm"
      dots$ltt_method <- NULL
      do.call(ltt_calibrate,
              c(list(sub, lambda, alpha = alpha[[g]],
                     delta = delta_group, B = B,
                     method = ltt_method), dots))
    }
  })
  names(results) <- groups

  table <- data.frame(
    group = groups,
    n = as.integer(table(group)),
    alpha = unname(alpha),
    lambda_hat = vapply(results, function(r) {
      if (is.null(r$lambda_hat) || length(r$lambda_hat) != 1L) NA_real_
      else r$lambda_hat
    }, numeric(1)),
    feasible = vapply(results, function(r) isTRUE(r$feasible),
                      logical(1)),
    stringsAsFactors = FALSE
  )

  structure(
    list(results = results, table = table, method = method,
         alpha = alpha, delta = delta,
         delta_per_group = delta_group,
         simultaneous = simultaneous),
    class = "riskcontrol_groups"
  )
}

#' @export
print.riskcontrol_groups <- function(x, ...) {
  cat("Group-conditional risk control (", toupper(x$method), ")\n",
      sep = "")
  if (x$method != "crc") {
    cat("  delta             :", format(x$delta),
        if (x$simultaneous) {
          sprintf(" (split over %d groups: %s each)\n",
                  nrow(x$table), format(x$delta_per_group))
        } else " (per group)\n", sep = "")
  }
  print(x$table, row.names = FALSE)
  invisible(x)
}

#' @rdname plot.riskcontrol
#' @export
plot.riskcontrol_groups <- function(x, ...) {
  G <- length(x$results)
  old_par <- graphics::par(mfrow = c(ceiling(sqrt(G)),
                                     ceiling(G / ceiling(sqrt(G)))))
  on.exit(graphics::par(old_par))
  for (g in names(x$results)) {
    plot(x$results[[g]], ...)
    graphics::title(sub = paste("group:", g))
  }
  invisible(x)
}
