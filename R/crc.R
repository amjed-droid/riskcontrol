#' Conformal risk control calibration
#'
#' Chooses the smallest (least conservative) value of `lambda` whose
#' adjusted empirical risk does not exceed the target level `alpha`:
#' \deqn{\hat\lambda = \inf\{\lambda : \frac{n}{n+1}\hat R_n(\lambda)
#'   + \frac{B}{n+1} \le \alpha\}.}
#' Under exchangeability of the calibration and test observations, losses
#' that are non-increasing in `lambda` and bounded above by `B`, and a loss
#' at the most conservative grid value that does not exceed `alpha`, the
#' selected value controls the expected test loss:
#' \eqn{E[L_{n+1}(\hat\lambda)] \le \alpha} (Angelopoulos, Bates, Fisch,
#' Lei and Schuster, 2024, Theorem 1). If no grid value satisfies the
#' inequality, the most conservative value is returned with
#' `feasible = FALSE`, following the convention of the original paper; the
#' guarantee then rests on the loss at that value not exceeding `alpha`.
#'
#' @param losses Numeric matrix of calibration losses in `[0, B]` (rows are
#'   calibration observations, columns correspond to `lambda`, each row
#'   non-increasing), or a `riskcontrol_losses` object from a loss-matrix
#'   helper, in which case `lambda` and `B` are taken from the object.
#' @param lambda Strictly increasing candidate parameter values, ordered
#'   from least to most conservative. Include the most conservative value
#'   available, at which the loss should not exceed `alpha`.
#' @param alpha Target risk level, a single number in `(0, B)`.
#' @param B Upper bound on the loss.
#' @return An object of class `riskcontrol_crc`: a list with components
#'   `lambda_hat` (selected value), `index` (its position in `lambda`),
#'   `feasible` (whether some grid value satisfied the adjusted-risk
#'   inequality), `alpha`, `B`, `n`, and `table`, a data frame with the
#'   empirical and adjusted risk at every grid value.
#' @references Angelopoulos, A. N., Bates, S., Fisch, A., Lei, L. and
#'   Schuster, T. (2024). Conformal Risk Control. In *Proceedings of the
#'   12th International Conference on Learning Representations*.
#'   \doi{10.48550/arXiv.2208.02814}
#' @examples
#' set.seed(1)
#' lambda <- seq(0.5, 1, by = 0.05)
#' # Loss 1 if a latent score exceeds lambda, else 0.
#' scores <- runif(500)
#' losses <- outer(scores, lambda, function(s, l) as.numeric(s > l))
#' crc_calibrate(losses, lambda, alpha = 0.1)
#' @export
crc_calibrate <- function(losses, lambda = NULL, alpha, B = 1) {
  resolved <- .resolve_losses(losses, lambda, B, missing(B))
  losses <- resolved$losses; lambda <- resolved$lambda; B <- resolved$B
  .validate_losses(losses, lambda, B = B,
                   require_increasing_lambda = TRUE,
                   require_monotone_loss = TRUE)
  .validate_alpha(alpha, B = B)

  n <- nrow(losses)
  risk <- empirical_risk(losses)
  adjusted <- (n / (n + 1)) * risk + B / (n + 1)
  ok <- adjusted <= alpha + 1e-12
  feasible <- any(ok)
  index <- if (feasible) which(ok)[1L] else length(lambda)

  structure(
    list(
      lambda_hat = lambda[index],
      index = index,
      feasible = feasible,
      alpha = alpha,
      B = B,
      n = n,
      table = data.frame(
        lambda = lambda,
        empirical_risk = risk,
        adjusted_risk = adjusted,
        satisfies = ok
      )
    ),
    class = "riskcontrol_crc"
  )
}

#' @export
print.riskcontrol_crc <- function(x, ...) {
  cat("Conformal risk control\n")
  cat("  target risk alpha :", format(x$alpha), "\n")
  cat("  calibration n     :", x$n, "\n")
  cat("  lambda_hat        :", format(x$lambda_hat), "\n")
  if (!x$feasible) {
    cat("  note: no grid value satisfied the adjusted-risk inequality;\n",
        "        the most conservative value was returned.\n", sep = "")
  }
  invisible(x)
}
