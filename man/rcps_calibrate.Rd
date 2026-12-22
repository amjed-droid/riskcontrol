\name{rcps_calibrate}
\alias{rcps_calibrate}
\title{Risk-controlling prediction sets calibration}
\usage{
rcps_calibrate(
  losses,
  lambda = NULL,
  alpha,
  delta = 0.1,
  B = 1,
  bound = c("wsr", "hoeffding", "bernstein")
)
}
\arguments{
\item{losses}{Numeric matrix of calibration losses in \eqn{[0, B]}; rows are
calibration observations, columns correspond to \code{lambda}, and each row
must be non-increasing.}

\item{lambda}{Strictly increasing candidate parameter values, ordered
from least to most conservative.}

\item{alpha}{Target risk level, a single number in \eqn{(0, B)}.}

\item{delta}{Guarantee-failure probability, a single number in \eqn{(0, 1)}.}

\item{B}{Upper bound on the loss.}

\item{bound}{Upper confidence bound to use: \code{"wsr"} (default),
\code{"hoeffding"} or \code{"bernstein"}.}
}
\value{
An object of class \code{riskcontrol_rcps}: a list with components
\code{lambda_hat} (selected value, or \code{NA} if none qualifies),
\code{index}, \code{feasible}, \code{alpha}, \code{delta}, \code{B},
\code{n}, \code{bound}, and \code{table}, a data frame with the empirical
risk and its upper confidence bound at every grid value.
}
\description{
Chooses the smallest (least conservative) value of \code{lambda} such that
an upper confidence bound on the risk stays below the target level
\code{alpha} at that value and at every more conservative grid value.
With i.i.d. calibration data and losses in \eqn{[0, B]} that are
non-increasing in \code{lambda}, the selected value satisfies
\eqn{P(R(\hat\lambda) \le \alpha) \ge 1 - \delta}, where the probability
is over the calibration sample (Bates, Angelopoulos, Lei, Malik and
Jordan, 2021). If no grid value qualifies, the procedure abstains:
\code{lambda_hat} is \code{NA} and \code{feasible} is \code{FALSE}.
}
\details{
Two bounds are available. \code{"wsr"} (the default) is the
Waudby-Smith-Ramdas hedged capital bound, which adapts to the variance
of the loss and is the bound Bates et al. recommend for bounded losses;
it is much tighter than Hoeffding when the loss variance is small.
\code{"hoeffding"} is the simple bound
\eqn{\hat R^+(\lambda) = \hat R_n(\lambda)
  + B\sqrt{\log(1/\delta)/(2n)}},
included for comparison and teaching.
}
\examples{
set.seed(1)
lambda <- seq(0.5, 1, by = 0.05)
scores <- runif(500)
losses <- outer(scores, lambda, function(s, l) as.numeric(s > l))
rcps_calibrate(losses, lambda, alpha = 0.1, delta = 0.1)
rcps_calibrate(losses, lambda, alpha = 0.1, delta = 0.1,
               bound = "hoeffding")
}
\references{
Bates, S., Angelopoulos, A. N., Lei, L., Malik, J. and Jordan, M. I.
(2021). Distribution-Free, Risk-Controlling Prediction Sets.
\doi{10.48550/arXiv.2101.02703}

Waudby-Smith, I. and Ramdas, A. (2024). Estimating Means of Bounded
Random Variables by Betting. \emph{Journal of the Royal Statistical
Society: Series B}, 86(1), 1--27. \doi{10.1093/jrsssb/qkad009}
}
