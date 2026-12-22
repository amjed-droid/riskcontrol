\name{loss_matrix_multilabel}
\alias{loss_matrix_multilabel}
\title{Loss matrix for multi-label classification}
\usage{
loss_matrix_multilabel(
  scores,
  y,
  lambda = seq(0, 1, by = 0.01),
  loss = c("fnr", "fdr")
)
}
\arguments{
\item{scores}{Numeric matrix of predicted label probabilities in
\eqn{[0, 1]}; rows are calibration observations, columns are labels.}

\item{y}{Binary matrix of true labels, same dimensions as \code{scores}.}

\item{lambda}{Strictly increasing grid in \eqn{[0, 1]}.}

\item{loss}{\code{"fnr"} (default) or \code{"fdr"}.}
}
\value{
An object of class \code{riskcontrol_losses}.
}
\description{
Builds a loss matrix for prediction sets
\eqn{\{k : \mathrm{score}_k \ge 1 - \lambda\}}. With \code{loss = "fnr"}
the loss is the per-observation false negative rate
\eqn{1 - \mathrm{recall}} (0 when the observation has no true labels),
which is non-increasing in \code{lambda} and suits
\code{\link{crc_calibrate}} and \code{\link{rcps_calibrate}}. With
\code{loss = "fdr"} the loss is the per-observation false discovery rate
\eqn{1 - \mathrm{precision}} (0 when the set is empty); it is not
monotone in \code{lambda}, so use it with \code{\link{ltt_calibrate}}
and the Bonferroni or Holm method, not with fixed-sequence testing.
}
\examples{
set.seed(1)
scores <- matrix(runif(400), nrow = 100, ncol = 4)
y <- matrix(rbinom(400, 1, 0.3), nrow = 100, ncol = 4)
lm <- loss_matrix_multilabel(scores, y)
rcps_calibrate(lm$losses, lm$lambda, alpha = 0.1, delta = 0.1)
}
