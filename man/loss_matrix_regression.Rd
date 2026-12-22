\name{loss_matrix_regression}
\alias{loss_matrix_regression}
\title{Loss matrix for regression intervals}
\usage{
loss_matrix_regression(y, lambda, pred = NULL, lower = NULL, upper = NULL)
}
\arguments{
\item{y}{Numeric vector of true values.}

\item{lambda}{Strictly increasing, non-negative grid of half-widths
(with \code{pred}) or expansion amounts (with \code{lower}/\code{upper}),
on the scale of \code{y}.}

\item{pred}{Numeric vector of point predictions, or \code{NULL}.}

\item{lower, upper}{Numeric vectors of base interval endpoints, or
\code{NULL}.}
}
\value{
An object of class \code{riskcontrol_losses}.
}
\description{
Builds the miscoverage loss matrix for prediction intervals. Supply
either point predictions \code{pred}, giving intervals
\eqn{[\mathrm{pred} - \lambda, \mathrm{pred} + \lambda]}, or base
intervals \code{lower}/\code{upper} (for example from quantile
regression), expanded to
\eqn{[\mathrm{lower} - \lambda, \mathrm{upper} + \lambda]}. The loss is
1 when \code{y} falls outside the interval and is non-increasing in
\code{lambda}, so controlling it at level \code{alpha} controls the
interval miscoverage rate.
}
\examples{
set.seed(1)
y <- rnorm(200)
pred <- y + rnorm(200, sd = 0.5)
lm <- loss_matrix_regression(y, lambda = seq(0, 2, by = 0.05),
                             pred = pred)
crc_calibrate(lm$losses, lm$lambda, alpha = 0.1)
}
