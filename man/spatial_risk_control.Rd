\name{spatial_risk_control}
\alias{spatial_risk_control}
\alias{spatial_weights}
\alias{effective_sample_size}
\alias{crc_calibrate_weighted}
\title{Spatially localized risk control}
\usage{
spatial_weights(coords, target, bandwidth)

effective_sample_size(weights, floor = 1)

crc_calibrate_weighted(
  losses,
  lambda = NULL,
  weights,
  alpha,
  B = 1,
  test_weight = 1
)
}
\arguments{
\item{coords}{Numeric matrix of calibration coordinates (rows are
observations).}

\item{target}{Numeric vector giving the target location, of length
\code{ncol(coords)}.}

\item{bandwidth}{Positive kernel bandwidth \code{h}, on the coordinate
scale; \code{spconform::select_bandwidth()} can choose it.}

\item{weights}{Non-negative calibration weights, one per row of
\code{losses}, with at least one positive value.}

\item{floor}{Minimum value for the effective sample size.}

\item{losses}{Numeric matrix of calibration losses, or a
\code{riskcontrol_losses} object.}

\item{lambda}{Candidate parameter values ordered from most
aggressive to safest; taken from \code{losses} when it is a
\code{riskcontrol_losses} object.}

\item{alpha}{Target risk level in \code{(0, B)}.}

\item{B}{Upper bound on the loss.}

\item{test_weight}{Weight of the test point, \eqn{w_{n+1}}. The
default 1 matches a kernel weight at distance zero.}
}
\value{
\code{spatial_weights()} returns a numeric vector of weights in
\code{(0, 1]}. \code{effective_sample_size()} returns a single number.
\code{crc_calibrate_weighted()} returns an object of class
\code{riskcontrol_crc} with extra fields \code{weights}, \code{test_weight}
and \code{ess}.
}
\description{
Bridges this package with the spatial conformal prediction
framework of the \code{spconform} package (Mao, Martin and Reich,
2021): calibration observations receive Gaussian kernel weights
\code{exp(-d^2 / (2 h^2))} by their distance \code{d} to a target location,
exactly as in \code{spconform}, and conformal risk control is then run
with those weights so that control is local to the target rather
than averaged over the whole calibration region.
}
\details{
\code{crc_calibrate_weighted()} implements the weighted form of
conformal risk control (the covariate-shift extension of
Angelopoulos et al., 2024): it chooses the smallest \code{lambda} with
\deqn{\frac{\sum_i w_i L_i(\lambda) + w_{n+1} B}
           {\sum_i w_i + w_{n+1}} \le \alpha.}
The exact expectation guarantee of weighted CRC holds under
weighted exchangeability, that is when the weights are the true
likelihood ratio between the test and calibration distributions.
Spatial kernel weights are not a likelihood ratio, so with them
this is practical local calibration under spatial dependence, not
an exact guarantee; it should be read the same way as the local
calibration in \code{spconform}. \code{effective_sample_size()} reports how
concentrated the weights are,
\eqn{(\sum w_i)^2 / \sum w_i^2}, optionally floored, which is the
quantity that governs how much local information the calibration
really contains.
}
\examples{
set.seed(1)
coords <- cbind(runif(500), runif(500))
lambda <- seq(0.5, 1, by = 0.05)
scores <- runif(500)
losses <- outer(scores, lambda, function(s, l) as.numeric(s > l))
w <- spatial_weights(coords, target = c(0.5, 0.5), bandwidth = 0.3)
effective_sample_size(w)
crc_calibrate_weighted(losses, lambda, weights = w, alpha = 0.1)
}
\references{
Mao, H., Martin, R. and Reich, B. J. (2021). Valid model-free
spatial prediction. Journal of the American Statistical
Association. The \code{spconform} package implements this framework.

Angelopoulos, A. N., Bates, S., Fisch, A., Lei, L. and Schuster,
T. (2024). Conformal Risk Control. arXiv:2208.02814.
}
