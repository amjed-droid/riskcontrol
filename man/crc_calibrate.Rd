\name{crc_calibrate}
\alias{crc_calibrate}
\title{Conformal risk control calibration}
\usage{
crc_calibrate(losses, lambda = NULL, alpha, B = 1)
}
\arguments{
\item{losses}{Numeric matrix of calibration losses in \eqn{[0, B]}; rows are
calibration observations, columns correspond to \code{lambda}, and each row
must be non-increasing.}

\item{lambda}{Strictly increasing candidate parameter values, ordered
from least to most conservative. Include the most conservative value
available, at which the loss should not exceed \code{alpha}.}

\item{alpha}{Target risk level, a single number in \eqn{(0, B)}.}

\item{B}{Upper bound on the loss.}
}
\value{
An object of class \code{riskcontrol_crc}: a list with components
\code{lambda_hat} (selected value), \code{index} (its position in
\code{lambda}), \code{feasible} (whether some grid value satisfied the
adjusted-risk inequality), \code{alpha}, \code{B}, \code{n}, and
\code{table}, a data frame with the empirical and adjusted risk at every
grid value.
}
\description{
Chooses the smallest (least conservative) value of \code{lambda} whose
adjusted empirical risk does not exceed the target level \code{alpha}:
\deqn{\hat\lambda = \inf\{\lambda : \frac{n}{n+1}\hat R_n(\lambda)
  + \frac{B}{n+1} \le \alpha\}.}
Under exchangeability of the calibration and test observations, losses
that are non-increasing in \code{lambda} and bounded above by \code{B}, and
a loss at the most conservative grid value that does not exceed
\code{alpha}, the selected value controls the expected test loss:
\eqn{E[L_{n+1}(\hat\lambda)] \le \alpha} (Angelopoulos, Bates, Fisch,
Lei and Schuster, 2024, Theorem 1). If no grid value satisfies the
inequality, the most conservative value is returned with
\code{feasible = FALSE}, following the convention of the original paper.
}
\examples{
set.seed(1)
lambda <- seq(0.5, 1, by = 0.05)
scores <- runif(500)
losses <- outer(scores, lambda, function(s, l) as.numeric(s > l))
crc_calibrate(losses, lambda, alpha = 0.1)
}
\references{
Angelopoulos, A. N., Bates, S., Fisch, A., Lei, L. and Schuster, T.
(2024). Conformal Risk Control. In \emph{Proceedings of the 12th
International Conference on Learning Representations}.
\doi{10.48550/arXiv.2208.02814}
}
