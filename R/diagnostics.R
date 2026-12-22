#' Diagnose a calibration loss matrix before calibrating
#'
#' Checks a calibration loss matrix against the assumptions and
#' practical requirements of the calibration functions, and reports
#' what would happen at a given target level before any guarantee is
#' claimed. This is a diagnostic, not a calibration: it never selects
#' a value of `lambda` for use, it only tells you whether the input is
#' well formed, whether the monotonicity and boundedness assumptions
#' hold, whether the calibration sample is large enough for
#' high-probability certification at `alpha` and `delta`, and whether
#' each method would find a feasible value.
#'
#' @param losses Numeric matrix of calibration losses (rows are
#'   calibration observations, columns correspond to `lambda`), or a
#'   `riskcontrol_losses` object from a loss-matrix helper.
#' @param lambda Candidate parameter values, ordered from most
#'   aggressive (least conservative) to safest (most conservative).
#' @param alpha Optional target risk level. When supplied, feasibility
#'   of [crc_calibrate()], [rcps_calibrate()] and [ltt_calibrate()] at
#'   this level is reported.
#' @param delta Guarantee-failure probability used for the
#'   high-probability feasibility checks.
#' @param B Upper bound on the loss.
#' @return An object of class `riskcontrol_diagnosis`: a list with
#'   `checks`, a data frame with one row per check (`check`, `status`
#'   one of `"ok"`, `"warning"` or `"problem"`, and `detail`), plus
#'   `n`, `grid_size`, `empirical_risk` and `monotone`.
#' @examples
#' set.seed(1)
#' lambda <- seq(0.5, 1, by = 0.05)
#' scores <- runif(500)
#' losses <- outer(scores, lambda, function(s, l) as.numeric(s > l))
#' diagnose_calibration(losses, lambda, alpha = 0.1)
#' @export
diagnose_calibration <- function(losses, lambda = NULL, alpha = NULL,
                                 delta = 0.1, B = 1) {
  resolved <- .resolve_losses(losses, lambda, B, missing(B))
  losses <- resolved$losses; lambda <- resolved$lambda; B <- resolved$B
  checks <- list()
  add <- function(check, status, detail) {
    checks[[length(checks) + 1L]] <<- data.frame(
      check = check, status = status, detail = detail,
      stringsAsFactors = FALSE
    )
  }

  if (!is.matrix(losses) || !is.numeric(losses)) {
    stop("`losses` must be a numeric matrix.", call. = FALSE)
  }
  n <- nrow(losses)
  m <- ncol(losses)
  add("dimensions", "ok",
      sprintf("%d calibration observations, %d candidate lambda values",
              n, m))

  if (any(!is.finite(losses))) {
    add("finite losses", "problem",
        "losses contain NA, NaN or infinite values")
  } else {
    add("finite losses", "ok", "all losses are finite")
  }
  if (length(lambda) != m || any(!is.finite(lambda))) {
    add("lambda", "problem",
        "lambda must be finite with one value per column of losses")
  } else if (anyDuplicated(lambda)) {
    add("lambda", "problem", "lambda contains duplicated values")
  } else if (m > 1L && any(diff(lambda) <= 0)) {
    add("lambda order", "warning",
        paste("lambda is not strictly increasing; crc_calibrate() and",
              "rcps_calibrate() require least-to-most conservative order"))
  } else {
    add("lambda order", "ok",
        "strictly increasing, least to most conservative")
  }

  tol <- 1e-10 * max(1, B)
  out_of_range <- sum(losses < -tol | losses > B + tol)
  if (out_of_range > 0) {
    add("loss range", "problem",
        sprintf("%d losses lie outside [0, B] with B = %s",
                out_of_range, format(B)))
  } else {
    add("loss range", "ok",
        sprintf("all losses in [0, %s]; observed range [%s, %s]",
                format(B), format(min(losses)), format(max(losses))))
  }
  binary <- all(losses %in% c(0, B))
  add("binary losses", "ok",
      if (binary) "losses are 0/B, so binary = TRUE is available in LTT"
      else "losses are not binary; use the standard Hoeffding-Bentkus p-value")

  monotone <- TRUE
  if (m > 1L) {
    increases <- losses[, -1L, drop = FALSE] -
      losses[, -m, drop = FALSE]
    bad_rows <- sum(rowSums(increases > tol) > 0)
    monotone <- bad_rows == 0
    if (monotone) {
      add("monotonicity", "ok",
          "every row is non-increasing in lambda (CRC and RCPS apply)")
    } else {
      add("monotonicity", "warning",
          sprintf(paste("%d of %d rows increase somewhere in lambda;",
                        "CRC and RCPS do not apply, use LTT"),
                  bad_rows, n))
    }
  }

  risk <- if (all(is.finite(losses))) unname(colMeans(losses)) else NULL
  if (!is.null(risk)) {
    add("empirical risk", "ok",
        sprintf("risk ranges from %s (most aggressive) to %s (safest)",
                format(round(risk[1], 4)),
                format(round(risk[m], 4))))
    if (m > 1L && any(diff(risk) > tol)) {
      add("risk curve", "warning",
          "empirical risk is not non-increasing in lambda")
    }
  }

  if (!is.null(alpha)) {
    .validate_alpha(alpha, B = B)
    .validate_delta(delta)
    # Calibration size at which the Hoeffding width alone fits under
    # alpha: a rough floor for high-probability certification.
    n_floor <- ceiling(log(1 / delta) / (2 * (alpha / B)^2))
    add("calibration size", if (n >= n_floor) "ok" else "warning",
        sprintf(paste("n = %d; Hoeffding-width floor for alpha = %s,",
                      "delta = %s is about n = %d"),
                n, format(alpha), format(delta), n_floor))
    if (!is.null(risk) && risk[m] > alpha) {
      add("safest value", "warning",
          sprintf(paste("empirical risk at the safest lambda is %s >",
                        "alpha = %s; extend the grid to safer values"),
                  format(round(risk[m], 4)), format(alpha)))
    }
    feasible <- function(expr) {
      tryCatch(isTRUE(expr$feasible), error = function(e) NA)
    }
    if (monotone && length(lambda) == m && !anyDuplicated(lambda) &&
        (m == 1L || all(diff(lambda) > 0)) && out_of_range == 0) {
      crc_ok <- feasible(crc_calibrate(losses, lambda, alpha, B = B))
      add("CRC feasibility", if (isTRUE(crc_ok)) "ok" else "warning",
          if (isTRUE(crc_ok)) "some grid value satisfies the adjusted-risk inequality"
          else "no grid value satisfies it; CRC would return the safest value")
      rcps_ok <- feasible(rcps_calibrate(losses, lambda, alpha,
                                         delta = delta, B = B))
      add("RCPS feasibility (WSR)",
          if (isTRUE(rcps_ok)) "ok" else "warning",
          if (isTRUE(rcps_ok)) "some grid value certifies the WSR bound"
          else "no grid value certifies; collect more calibration data or relax alpha/delta")
    }
    if (length(lambda) == m && out_of_range == 0) {
      ltt <- tryCatch(
        ltt_calibrate(losses, lambda, alpha, delta = delta, B = B,
                      method = "holm", binary = binary),
        error = function(e) NULL
      )
      if (!is.null(ltt)) {
        add("LTT feasibility (Holm)",
            if (ltt$feasible) "ok" else "warning",
            sprintf("%d of %d values would be certified",
                    length(ltt$certified), m))
      }
    }
  }

  structure(
    list(
      checks = do.call(rbind, checks),
      n = n,
      grid_size = m,
      empirical_risk = risk,
      monotone = monotone,
      binary = binary,
      alpha = alpha,
      delta = delta,
      B = B
    ),
    class = "riskcontrol_diagnosis"
  )
}

#' @export
print.riskcontrol_diagnosis <- function(x, ...) {
  cat("Calibration diagnosis\n")
  for (i in seq_len(nrow(x$checks))) {
    cat(sprintf("  [%-7s] %s: %s\n", x$checks$status[i],
                x$checks$check[i], x$checks$detail[i]))
  }
  invisible(x)
}
