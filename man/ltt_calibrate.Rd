\name{ltt_calibrate}
\alias{ltt_calibrate}
\title{Learn then Test calibration}
\usage{
ltt_calibrate(
  losses,
  lambda = NULL,
  alpha,
  delta = 0.1,
  B = 1,
  method = c("bonferroni", "holm", "fixed_sequence"),
  binary = FALSE
)
}
\arguments{
\item{losses}{Numeric matrix of calibration losses in \eqn{[0, B]}; rows are
calibration observations and columns correspond to \code{lambda}. No
monotonicity is required.}

\item{lambda}{Candidate parameter values ordered from most aggressive
(least conservative) to safest (most conservative). The first certified
value in this order is reported as \code{lambda_hat}.}

\item{alpha}{Target risk level, a single number in \eqn{(0, B)}.}

\item{delta}{FWER level, a single number in \eqn{(0, 1)}.}

\item{B}{Upper bound on the loss.}

\item{method}{Multiple-testing procedure: \code{"bonferroni"},
\code{"holm"} or \code{"fixed_sequence"}.}

\item{binary}{Set to \code{TRUE} when every loss is 0 or \code{B}, for the
tighter binary Hoeffding-Bentkus p-value; see \code{\link[=hb_pvalue]{hb_pvalue()}}.}
}
\value{
An object of class \code{riskcontrol_ltt}: a list with components
\code{lambda_hat} (first certified value in the supplied order, or
\code{NA} if none is certified), \code{certified} (all certified values),
\code{index}, \code{feasible}, \code{alpha}, \code{delta}, \code{B},
\code{n}, \code{method}, and \code{table}, a data frame with the empirical
risk, p-value and certification status at every grid value.
}
\description{
Certifies candidate parameter values whose risk is controlled at level
\code{alpha}, by testing \eqn{H_j: R(\lambda_j) > \alpha} for each grid
value with a Hoeffding-Bentkus p-value and applying a family-wise error
rate (FWER) controlling procedure at level \code{delta}. With i.i.d.
calibration data and losses in \eqn{[0, B]}, every certified value
simultaneously satisfies \eqn{R(\lambda) \le \alpha} with probability at
least \eqn{1 - \delta} over the calibration sample, so any certified value
may be selected, even using the same data (Angelopoulos, Bates, Candes,
Jordan and Lei, 2022, Theorem 1). The loss need not be monotone in
\code{lambda}. For \code{method = "fixed_sequence"}, testing starts from
the safest end of the grid and moves towards more aggressive values,
stopping at the first value that cannot be certified.
}
\examples{
set.seed(1)
lambda <- seq(0.5, 1, by = 0.05)
scores <- runif(500)
losses <- outer(scores, lambda, function(s, l) as.numeric(s > l))
ltt_calibrate(losses, lambda, alpha = 0.1, delta = 0.1,
              method = "fixed_sequence")
}
\references{
Angelopoulos, A. N., Bates, S., Candes, E. J., Jordan, M. I. and Lei, L.
(2022). Learn then Test: Calibrating Predictive Algorithms to Achieve Risk
Control. \doi{10.48550/arXiv.2110.01052}
}
