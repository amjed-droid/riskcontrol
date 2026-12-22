\name{loss_matrix_binary}
\alias{loss_matrix_binary}
\title{Loss matrix for binary classification}
\usage{
loss_matrix_binary(
  scores,
  y,
  lambda = seq(0, 1, by = 0.01),
  loss = c("fnr", "fpr")
)
}
\arguments{
\item{scores}{Numeric vector of predicted probabilities of the
positive class, in \eqn{[0, 1]}.}

\item{y}{Binary true labels, 0/1, one per observation.}

\item{lambda}{Strictly increasing grid in \eqn{[0, 1]}.}

\item{loss}{\code{"fnr"} (default) or \code{"fpr"}.}
}
\value{
An object of class \code{riskcontrol_losses}.
}
\description{
Builds a loss matrix for the rule "predict positive when
\code{scores >= 1 - lambda}". With \code{loss = "fnr"} the loss is 1 for
a missed positive and 0 otherwise, so its expectation is the joint
probability of a positive case being missed; it is non-increasing in
\code{lambda}. With \code{loss = "fpr"} the loss is 1 for a false alarm;
it is non-decreasing in \code{lambda}, so use it with
\code{\link{ltt_calibrate}} and the Bonferroni or Holm method. To control
the false negative rate among positives only, pass calibration
observations with \code{y == 1} (and likewise \code{y == 0} for the false
positive rate).
}
\examples{
set.seed(1)
scores <- runif(200)
y <- rbinom(200, 1, scores)
lm <- loss_matrix_binary(scores[y == 1], y[y == 1])
crc_calibrate(lm$losses, lm$lambda, alpha = 0.1)
}
