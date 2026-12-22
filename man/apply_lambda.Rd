\name{apply_lambda}
\alias{apply_lambda}
\alias{prediction_sets}
\alias{binary_decisions}
\alias{prediction_intervals}
\title{Apply a calibrated lambda to new data}
\usage{
prediction_sets(scores, lambda)

binary_decisions(scores, lambda)

prediction_intervals(pred = NULL, lambda, lower = NULL, upper = NULL)
}
\arguments{
\item{scores}{Numeric matrix of predicted probabilities in
\code{[0, 1]} for \code{prediction_sets()} (rows are observations, columns
are classes or labels; column names become set labels), or a
numeric vector of positive-class scores for
\code{binary_decisions()}.}

\item{lambda}{A single number, or a calibration result with a
non-missing \code{lambda_hat}.}

\item{pred}{Point predictions for \code{prediction_intervals()}.}

\item{lower, upper}{Base interval bounds to expand by \code{lambda}.}
}
\value{
\code{prediction_sets()} returns a list of label vectors, one
per observation. \code{binary_decisions()} returns a logical vector.
\code{prediction_intervals()} returns a data frame with \code{lower} and
\code{upper} columns.
}
\description{
Turns a calibrated parameter value into predictions on new data,
using exactly the rules the loss-matrix helpers calibrate:
prediction sets \eqn{\{k : \text{score}_k \ge 1 - \lambda\}} for
classification and multi-label tasks, positive decisions when
\code{score >= 1 - lambda} for binary tasks, and intervals
\code{pred +/- lambda} or \code{[lower - lambda, upper + lambda]} for
regression. \code{lambda} may be a number or a calibration result, in
which case its \code{lambda_hat} is used; applying a result that
abstained (\code{lambda_hat = NA}) is an error, since no value was
certified.
}
\examples{
set.seed(1)
lambda <- seq(0.5, 1, by = 0.05)
scores <- runif(500)
losses <- outer(scores, lambda, function(s, l) as.numeric(s > l))
fit <- rcps_calibrate(losses, lambda, alpha = 0.1, delta = 0.1)
binary_decisions(c(0.2, 0.9), fit)
prediction_intervals(pred = c(10, 20), lambda = 2.5)
class_scores <- matrix(runif(3 * 4), 3, 4,
                       dimnames = list(NULL, letters[1:4]))
prediction_sets(class_scores, lambda = 0.8)
}
