\name{loss_matrix_classification}
\alias{loss_matrix_classification}
\title{Loss matrix for multi-class classification}
\usage{
loss_matrix_classification(scores, y, lambda = seq(0, 1, by = 0.01))
}
\arguments{
\item{scores}{Numeric matrix of predicted class probabilities in
\eqn{[0, 1]}; rows are calibration observations, columns are classes.
Column names, if present, are used to match character or factor \code{y}.}

\item{y}{True class of each observation: integer indices in
\code{1:ncol(scores)}, or labels matching \code{colnames(scores)}.}

\item{lambda}{Strictly increasing grid in \eqn{[0, 1]}.}
}
\value{
An object of class \code{riskcontrol_losses} with components
\code{losses} (0/1 miscoverage matrix), \code{lambda}, \code{task},
\code{loss}, \code{B} and \code{monotone}.
}
\description{
Builds the miscoverage loss matrix for prediction sets
\eqn{\{k : \mathrm{score}_k \ge 1 - \lambda\}}: larger \code{lambda}
gives larger sets and smaller loss, so the loss is non-increasing in
\code{lambda} and can be used with \code{\link{crc_calibrate}} and
\code{\link{rcps_calibrate}} as well as \code{\link{ltt_calibrate}}.
Controlling this loss at level \code{alpha} is controlling the
miscoverage rate of the sets.
}
\examples{
set.seed(1)
scores <- matrix(runif(300), nrow = 100, ncol = 3)
scores <- scores / rowSums(scores)
y <- sample(1:3, 100, replace = TRUE)
lm <- loss_matrix_classification(scores, y)
crc_calibrate(lm$losses, lm$lambda, alpha = 0.1)
}
